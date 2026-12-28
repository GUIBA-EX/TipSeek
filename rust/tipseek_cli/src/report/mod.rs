//! Offline report. Only read explicitly selected summary fields, never raw reads or commands.
mod matrix;
use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, Write};
use std::path::Path;

pub(super) const HELP: &str = "Usage: tipseek report -i RUN_DIR -o NEW.html
  Build a self-contained offline report from completed TipSeek results.
  -i, --input    Run directory (also accepts a standalone SCO output)
  -o, --output   New HTML file. Existing files are never replaced.
  --compare DIR  Pair Standard input with a Sensitive SCO directory.
  Open in a modern browser with JavaScript enabled. No server required.";

fn escape(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
}

fn invalid(s: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, s)
}

fn pairs(path: &Path) -> io::Result<BTreeMap<String, String>> {
    let mut values = BTreeMap::new();
    if path.is_file() {
        for line in BufReader::new(File::open(path)?).lines() {
            if let Some((key, value)) = line?.split_once('\t') {
                values.insert(key.into(), value.into());
            }
        }
    }
    Ok(values)
}

fn section(html: &mut String, kind: &str, data: &str) {
    html.push_str(&format!(
        "<textarea hidden data-kind=\"{kind}\">{}</textarea>\n",
        escape(data)
    ));
}

// Read a row at a time. In particular the model table can contain millions of
// competing alignments. Collapse these by sample before serializing the report.
fn read(
    path: &Path,
    fields: &str,
    kind: &str,
    sample: Option<&str>,
    data: &mut String,
    html: &mut String,
) -> io::Result<()> {
    let mut input = BufReader::new(File::open(path)?);
    let mut line = String::new();
    input.read_line(&mut line)?;
    let header = std::mem::take(&mut line);
    let keys: Vec<_> = header.trim_end().split('\t').collect();
    let selected: Vec<_> = fields
        .split_whitespace()
        .map(|key| {
            let name = key.trim_start_matches('#');
            let index = keys
                .iter()
                .position(|x| *x == name)
                .ok_or_else(|| invalid(&format!("missing column {name}")))?;
            Ok((index, key.starts_with('#')))
        })
        .collect::<io::Result<_>>()?;
    let mut families = matrix::Families::new(&keys);
    let mut models = BTreeMap::<String, [u64; 6]>::new();
    let mut row = 1;
    loop {
        line.clear();
        if input.read_line(&mut line)? == 0 {
            break;
        }
        row += 1;
        let s = line.trim_end_matches(['\n', '\r']);
        if s.is_empty() {
            continue;
        }
        let cells: Vec<_> = s.split('\t').collect();
        if cells.len() != keys.len() {
            return Err(invalid(&format!("incomplete row {row}")));
        }
        for &(i, numeric) in &selected {
            if numeric
                && !(kind == "flanks" && cells[i] == "NA")
                && cells[i].parse::<u64>().is_err()
            {
                return Err(invalid(&format!("invalid {} at row {row}", keys[i])));
            }
        }
        let column = |n: usize| cells[selected[n].0];
        if kind == "exon" && !matches!(column(1), "0" | "1") {
            return Err(invalid(&format!("invalid selection flag at row {row}")));
        }
        if matches!(kind, "uce" | "projection" | "sco" | "population") {
            let (part, total) = match kind {
                "uce" => (1, 2),
                "population" => (3, 2),
                _ => (2, 3),
            };
            if column(part).parse::<u64>().unwrap() > column(total).parse::<u64>().unwrap() {
                return Err(invalid(&format!("numerator exceeds total at row {row}")));
            }
        }
        if kind == "exon" {
            families.observe(column(0), &cells, column(1) == "1");
            let m = models.entry(column(0).into()).or_default();
            m[0] += 1;
            if column(1) == "1" {
                m[1] += 1;
                m[2] += u64::from(column(2) == "complete");
                for (i, count) in m.iter_mut().enumerate().skip(3) {
                    *count = count
                        .checked_add(column(i).parse::<u64>().unwrap())
                        .ok_or_else(|| invalid("model totals overflow"))?;
                }
            }
        } else {
            if let Some(name) = sample {
                data.push_str(name);
                data.push('\t');
            }
            for (n, &(i, _)) in selected.iter().enumerate() {
                if n > 0 {
                    data.push('\t');
                }
                data.push_str(cells[i]);
            }
            data.push('\n');
        }
    }
    families.finish(html);
    for (name, m) in models {
        data.push_str(&format!(
            "{name}\t{}\t{}\t{}\t{}\t{}\t{}\n",
            m[0], m[1], m[2], m[3], m[4], m[5]
        ));
    }
    Ok(())
}

#[cfg(test)]
fn build(root: &Path) -> io::Result<String> {
    render(root, None)
}

fn render(root: &Path, comparison: Option<&Path>) -> io::Result<String> {
    let mut blocks = String::new();
    let state = pairs(&root.join("workflow_status.tsv"))?;
    if let Some(status) = state.get("state") {
        if status != "succeeded" {
            return Err(invalid(&format!("run state: {status}")));
        }
    }
    let mode = pairs(&root.join("manifest/sco_mode.tsv"))?;
    // A leading # marks a required unsigned count. Keep fields in the order used by view.js.
    let sources = [
        (
            "uce",
            "sample_summary.tsv",
            "sample #accepted_loci #reference_targets median_contig_bp median_left_bp median_right_bp #rejected_loci #near_tie_loci",
        ),
        (
            "sco",
            "manifest/sco_recovery.tsv",
            "sample family_id #observed_nt #length_nt #missing_nt #conflict_nt status",
        ),
        (
            "exon",
            "exon/models/gene_models.tsv",
            "sample #selected state #cds_length #exon_count #intron_count",
        ),
        (
            "projection",
            "exon/manifest/sco_recovery.tsv",
            "sample family_id #observed_nt #length_nt #missing_nt #conflict_nt status",
        ),
        (
            "gene",
            "gene/family_summary.tsv",
            "family_id family_state #one_candidate_samples #multiple_candidate_samples #uncertain_samples #not_recovered_samples",
        ),
        (
            "flanks",
            "uce_flanks.tsv",
            "sample locus #left_bp #right_bp",
        ),
        (
            "population",
            "population/mapping/mapping_qc.tsv",
            "sample status #total_reads #mapped_reads coverage_breadth mean_depth",
        ),
        (
            "rad",
            "rad_matrix/rad_sample_locus.tsv",
            "sample locus r1_status r2_status joint_status",
        ),
        (
            "te",
            "04_quantify/repeat_signal.tsv",
            "sample_id equivalence_id signal_rpm class confidence",
        ),
        (
            "time",
            "performance/stages.tsv",
            "source stage seconds",
        ),
        (
            "memory",
            "performance/memory.tsv",
            "max_process_rss_kib sampled_tree_peak_rss_kib interval_ms",
        ),
    ];
    for (kind, file, fields) in sources {
        let path = root.join(file);
        if !path.is_file() {
            continue;
        }
        let mut data = String::new();
        read(&path, fields, kind, None, &mut data, &mut blocks)
            .map_err(|e| invalid(&format!("{file}: {e}")))?;
        section(&mut blocks, kind, &data);
    }
    let samples = matrix::children(root)?;
    if root.join("sample_summary.tsv").is_file() {
        matrix::assembly(&samples, &mut blocks)?;
    }
    if root.join("gene/family_summary.tsv").is_file() {
        matrix::calls(root, &mut blocks)?;
    }
    if let Some(other) = comparison {
        matrix::compare(root, other, &mut blocks)?;
    }
    for (kind, file, fields) in [
        (
            "mito",
            "mito/mitochondrial_assembly_summary.tsv",
            "status longest_contig ambiguous_bases resolution_reason",
        ),
        (
            "profile",
            "marker_profile/marker_reference_support.tsv",
            "reference_id #hit_queries fractional_queries #singleton_queries ambiguity_status",
        ),
        (
            "its2",
            "marker_profile/its2_candidates.tsv",
            "variant copy_mode source_status",
        ),
    ] {
        let mut data = String::new();
        for dir in &samples {
            let path = dir.join(file);
            if !path.is_file() {
                continue;
            }
            let name = dir
                .file_name()
                .unwrap()
                .to_string_lossy()
                .replace(['\n', '\t', '\r'], " ");
            if kind == "mito" {
                let values = pairs(&path)?;
                data.push_str(&name);
                for key in fields.split_whitespace() {
                    data.push('\t');
                    data.push_str(values.get(key).map_or("NA", String::as_str));
                }
                data.push('\n');
            } else {
                read(&path, fields, kind, Some(&name), &mut data, &mut blocks)
                    .map_err(|e| invalid(&format!("{file}: {e}")))?;
            }
        }
        if !data.is_empty() {
            section(&mut blocks, kind, &data)
        }
    }
    if blocks.is_empty() {
        return Err(invalid("no supported summaries found in the run directory"));
    }
    let title = root
        .canonicalize()?
        .file_name()
        .unwrap_or_default()
        .to_string_lossy()
        .into_owned();
    let version = pairs(&root.join("workflow_manifest.tsv"))?;
    let title = if let Some(v) = version.get("tool_version") {
        format!("{title} · TipSeek {v}")
    } else {
        title
    };
    let sco = mode
        .get("standard")
        .map(|_| "Standard")
        .or_else(|| mode.get("sensitive").map(|_| "Sensitive"))
        .unwrap_or("");
    Ok(include_str!("page.html")
        .replace("@STYLE@", include_str!("style.css"))
        .replace("@MATRIX@", include_str!("matrix.js"))
        .replace("@SCRIPT@", include_str!("view.js"))
        .replace("@VERSION@", env!("CARGO_PKG_VERSION"))
        .replace("@MODE@", sco)
        .replace(
            "@DATA@",
            &format!("<span hidden id=\"run\">{}</span>{blocks}", escape(&title)),
        ))
}

pub(super) fn execute(args: &[String]) -> Result<(), String> {
    let (mut input, mut output, mut comparison) = (None, None, None);
    for chunk in args.chunks(2) {
        let slot = match chunk[0].as_str() {
            "--compare" => &mut comparison,
            "-i" | "--input" => &mut input,
            "-o" | "--output" => &mut output,
            _ => return Err(HELP.into()),
        };
        if chunk.len() != 2 || slot.is_some() {
            return Err(HELP.into());
        }
        *slot = Some(Path::new(&chunk[1]));
    }
    let dest = output.ok_or(HELP)?;
    if !matches!(
        dest.extension().and_then(|x| x.to_str()),
        Some("html" | "htm")
    ) {
        return Err(HELP.into());
    }
    let html = render(input.ok_or(HELP)?, comparison).map_err(|e| e.to_string())?;
    let mut file = File::create_new(dest).map_err(|e| format!("{}: {e}", dest.display()))?;
    file.write_all(html.as_bytes()).map_err(|e| e.to_string())?;
    println!("Report saved to {}", dest.display());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn example(name: &str) -> std::path::PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../examples")
            .join(name)
    }

    #[test]
    fn example_summaries_match_exported_values() {
        let uce = build(&example("01_UCE/expected/uce")).unwrap();
        assert!(uce.contains("1_Demo\t1\t1\t662\t171\t161"));
        assert!(uce.contains("1_Demo\tuce1\t171\t161"));
        let exon = build(&example("03_Exon_SCO/expected/exon")).unwrap();
        assert!(exon.contains("1_Demo\t1\t1\t1\t900\t2\t1"));
        for mode in ["standard", "sensitive"] {
            let sco = build(&example(&format!("03_Exon_SCO/expected/{mode}"))).unwrap();
            assert!(sco.contains("1_Demo\tsco1\t900\t900\t0\t0"));
        }
    }

    #[test]
    fn invalid_inputs_and_overwrite_are_rejected() {
        let dir = std::env::temp_dir().join(format!("tipseek-report-{}", std::process::id()));
        fs::create_dir(&dir).unwrap();
        let path = dir.join("uce_flanks.tsv");
        let dest = dir.join("report.html");
        let args = [
            "-i".into(),
            dir.display().to_string(),
            "-o".into(),
            dest.display().to_string(),
        ];
        assert!(execute(&args).is_err());
        let header = "sample\tlocus\tleft_bp\tright_bp\n";
        fs::write(&path, format!("{header}s\ta\tbad\t42\n")).unwrap();
        assert!(execute(&args).is_err());
        assert!(!dest.exists());
        fs::write(
            &path,
            format!("{header}</textarea><script>x</script>\ta\t10\t42\n"),
        )
        .unwrap();
        execute(&args).unwrap();
        let page = fs::read_to_string(&dest).unwrap();
        assert!(page.contains("&lt;/textarea&gt;&lt;script&gt;"));
        assert!(execute(&args).is_err());
        assert_eq!(fs::read_to_string(&dest).unwrap(), page);
        fs::write(dir.join("workflow_status.tsv"), "state\tfailed\n").unwrap();
        assert!(build(&dir).is_err());
        fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn population_mapping_uses_total_reads_as_denominator() {
        let dir = std::env::temp_dir().join(format!("tipseek-pop-report-{}", std::process::id()));
        let sub = dir.join("population/mapping");
        fs::create_dir_all(&sub).unwrap();
        let file = sub.join("mapping_qc.tsv");
        let header = "sample\tstatus\ttotal_reads\tmapped_reads\tcoverage_breadth\tmean_depth\n";
        fs::write(&file, format!("{header}S1\tok\t100\t80\t0.95\t24\n")).unwrap();
        assert!(build(&dir).unwrap().contains("S1\tok\t100\t80"));
        fs::write(&file, format!("{header}S1\tok\t100\t110\t0.95\t24\n")).unwrap();
        assert!(build(&dir).is_err());
        fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn matrix_keeps_zeroes_missing_measurements_and_distinct_gene_calls() {
        let dir = std::env::temp_dir().join(format!("tipseek-matrix-{}", std::process::id()));
        let gene = dir.join("gene/samples/S");
        fs::create_dir_all(&gene).unwrap();
        fs::write(
            dir.join("uce_flanks.tsv"),
            "sample\tlocus\tleft_bp\tright_bp\nS\tX\tNA\tNA\nS\tY\t0\t120\n",
        )
        .unwrap();
        fs::write(dir.join("gene/family_summary.tsv"),"family_id\tfamily_state\tone_candidate_samples\tmultiple_candidate_samples\tuncertain_samples\tnot_recovered_samples\n").unwrap();
        fs::write(gene.join("family_calls.tsv"),"sample\tfamily_id\tstate\tcandidate_count\tqc_flags\nS\tX\tuncertain\t0\tlow\nS\tY\tnot_recovered\t0\tpass\n").unwrap();
        let html = build(&dir).unwrap();
        assert!(html.contains("S\tX\tNA\tNA\nS\tY\t0\t120"));
        assert!(html.contains("S\tX\tuncertain\t0\tlow\nS\tY\tnot_recovered"));
        fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn pairs_require_same_reference_length_and_unique_keys() {
        let dir = std::env::temp_dir().join(format!("tipseek-pair-{}", std::process::id()));
        let a = dir.join("standard");
        let b = dir.join("sensitive");
        for (root, mode) in [(&a, "standard"), (&b, "sensitive")] {
            fs::create_dir_all(root.join("manifest")).unwrap();
            fs::write(
                root.join("manifest/sco_mode.tsv"),
                format!("mode\tpanel\n{mode}\ttrue\n"),
            )
            .unwrap();
        }
        let header="sample\tfamily_id\tprotein_reference\tlength_nt\tobserved_nt\tmissing_nt\tconflict_nt\tstatus\n";
        fs::write(
            a.join("manifest/sco_recovery.tsv"),
            format!("{header}S\tX\tA\t12\t3\t9\t0\tok\nS\tY\tA\t12\t0\t12\t0\tok\n"),
        )
        .unwrap();
        let file = b.join("manifest/sco_recovery.tsv");
        let line = "S\tX\tA\t12\t9\t3\t0\tok\n";
        fs::write(&file, format!("{header}{line}S\tY\tB\t12\t9\t3\t0\tok\n")).unwrap();
        let html = render(&a, Some(&b)).unwrap();
        assert!(html.contains("S\tX\t3\t9\t12\tA\n</textarea>"));
        assert!(render(&b, Some(&a)).is_err());
        for bad in [line.replace("12", "15"), format!("{line}{line}")] {
            fs::write(&file, format!("{header}{bad}")).unwrap();
            assert!(render(&a, Some(&b)).is_err());
        }
        fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn highest_selected_coverage_keeps_its_own_identity() {
        let mut model = matrix::Families::new(&[
            "family_id",
            "protein_coverage",
            "identity",
            "cds_length",
            "frameshifts",
            "internal_stops",
        ]);
        for (coverage, identity, selected) in [
            ("0.6", "0.8", true),
            ("0.9", "0.7", true),
            ("1", "1", false),
        ] {
            model.observe("S", &["A", coverage, identity, "90", "0", "0"], selected);
        }
        let mut html = String::new();
        model.finish(&mut html);
        assert!(html.contains("S\tA\t0.9\t0.7\t90\t0\t0"));
    }
}
