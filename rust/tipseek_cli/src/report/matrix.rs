//! Extra report inputs. Keep unavailable measurements distinct from real zeroes.
use super::*;

pub(super) fn embed(html: &mut String, id: &str, data: &str) {
    if !data.is_empty() {
        html.push_str(&format!(
            "<textarea hidden id=\"{id}\">{}</textarea>\n",
            escape(data)
        ));
    }
}

pub(super) fn calls(root: &Path, html: &mut String) -> io::Result<()> {
    let path = root.join("gene/samples");
    if !path.is_dir() {
        return Ok(());
    }
    let mut calls = String::new();
    for entry in children(&path)? {
        let file = entry.join("family_calls.tsv");
        if file.is_file() {
            read(
                &file,
                "sample family_id state #candidate_count qc_flags",
                "calls",
                None,
                &mut calls,
                html,
            )?;
        }
    }
    embed(html, "calls", &calls);
    Ok(())
}

pub(super) fn children(path: &Path) -> io::Result<Vec<std::path::PathBuf>> {
    let mut dirs = Vec::new();
    for entry in fs::read_dir(path)? {
        let entry = entry?;
        if entry.file_type()?.is_dir() {
            dirs.push(entry.path())
        }
    }
    dirs.sort();
    Ok(dirs)
}

pub(super) fn assembly(dirs: &[std::path::PathBuf], html: &mut String) -> io::Result<()> {
    let mut data = String::new();
    for dir in dirs {
        let path = dir.join("uce_assembly_summary.csv");
        if !path.is_file() {
            continue;
        }
        let sample = dir
            .file_name()
            .unwrap()
            .to_string_lossy()
            .replace(['\n', '\r', '\t'], " ");
        for (locus, row) in crate::read_uce_summary(&path)
            .map_err(|e| invalid(&e))?
            .rows
        {
            let get = |k: &str| row.get(k).map(String::as_str).unwrap_or("NA");
            let accepted = u8::from(crate::uce_row_accepted(Some(&row)));
            let line = format!(
                "{sample}\t{locus}\t{accepted}\t{}\t{}\t{}\t{}\n",
                get("selected_contig_length"),
                get("read_count"),
                get("status"),
                get("rejection_reason")
            );
            if line.matches('\t').count() != 6 {
                return Err(invalid("unexpected tab in UCE summary"));
            }
            data.push_str(&line);
        }
    }
    embed(html, "assembly", &data);
    Ok(())
}

// Multiple selected hits may represent fragments or competing protein references.
// Report all selected hits in the overview; take one coherent row here, never a sum.
#[derive(Default)]
pub(super) struct Families {
    fields: Option<[usize; 6]>,
    best: BTreeMap<(String, String), (f64, String)>,
}
impl Families {
    pub(super) fn new(keys: &[&str]) -> Self {
        let fields = [
            "family_id",
            "protein_coverage",
            "identity",
            "cds_length",
            "frameshifts",
            "internal_stops",
        ]
        .map(|name| keys.iter().position(|k| *k == name));
        Self {
            fields: fields
                .iter()
                .all(Option::is_some)
                .then(|| fields.map(Option::unwrap)),
            ..Default::default()
        }
    }
    pub(super) fn observe(&mut self, sample: &str, cells: &[&str], selected: bool) {
        let Some([family, cov, id, cds, shift, stop]) = self.fields else {
            return;
        };
        let hit = self
            .best
            .entry((sample.to_owned(), cells[family].to_owned()))
            .or_insert_with(|| (-1.0, "NA\tNA\tNA\tNA\tNA".into()));
        let x = cells[cov].parse::<f64>().unwrap_or(-1.0);
        if selected && x.is_finite() && x >= 0.0 && x > hit.0 {
            *hit = (x, [cov, id, cds, shift, stop].map(|i| cells[i]).join("\t"));
        }
    }
    pub(super) fn finish(self, html: &mut String) {
        let mut data = String::new();
        for ((sample, family), (_, row)) in self.best {
            data.push_str(&format!("{sample}\t{family}\t{row}\n"));
        }
        embed(html, "familyModels", &data);
    }
}

pub(super) fn compare(root: &Path, other: &Path, html: &mut String) -> io::Result<()> {
    let mut runs = Vec::new();
    for (dir, mode) in [(root, "standard"), (other, "sensitive")] {
        if !pairs(&dir.join("manifest/sco_mode.tsv"))?.contains_key(mode)
            || pairs(&dir.join("workflow_status.tsv"))?
                .get("state")
                .is_some_and(|s| s != "succeeded")
        {
            return Err(invalid(&format!(
                "expected completed {mode} SCO output: {}",
                dir.display()
            )));
        }
        let mut data = String::new();
        read(
            &dir.join("manifest/sco_recovery.tsv"),
            "sample family_id #observed_nt #length_nt protein_reference",
            "sco",
            None,
            &mut data,
            html,
        )?;
        runs.push(data);
    }
    let mut index = BTreeMap::new();
    let mut paired = String::new();
    for line in runs[0].lines() {
        let r: Vec<_> = line.split('\t').collect();
        if index.insert((r[0], r[1]), (r[2], r[3], r[4])).is_some() {
            return Err(invalid("duplicate Standard sample/family"));
        }
    }
    let mut seen = std::collections::BTreeSet::new();
    for line in runs[1].lines() {
        let r: Vec<_> = line.split('\t').collect();
        let key = (r[0], r[1]);
        if !seen.insert(key) {
            return Err(invalid("duplicate Sensitive sample/family"));
        }
        let Some(&(observed, length, reference)) = index.get(&key) else {
            continue;
        };
        if length == r[3]
            && length.parse::<u64>().unwrap() > 0
            && reference == r[4]
            && !matches!(reference, "" | "NA" | ".")
        {
            paired.push_str(&format!(
                "{}\t{}\t{observed}\t{}\t{length}\t{reference}\n",
                r[0], r[1], r[2]
            ));
        }
    }
    if paired.is_empty() {
        return Err(invalid(
            "no comparable sample/family/reference/length pairs",
        ));
    }
    embed(html, "paired", &paired);
    embed(
        html,
        "pairTotals",
        &format!("{}\t{}", index.len(), seen.len()),
    );
    Ok(())
}
