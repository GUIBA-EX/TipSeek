//! Share the immutable probe index across fallback decisions and optional QC.
//! Flank coordinates describe the selected probe, never inferred missing bases.
use super::*;
use uce_filter_core::{alignment::align_marker, index::UceIndex};

#[derive(Clone, Default)]
pub struct Probes(Arc<std::sync::OnceLock<Result<UceIndex, String>>>);
impl std::fmt::Debug for Probes {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("Probes")
    }
}
impl Probes {
    pub fn get(&self, reference: &Path) -> Result<&UceIndex, String> {
        self.0
            .get_or_init(|| UceIndex::build_split_with_verify_k(reference, reference, 11, 11))
            .as_ref()
            .map_err(Clone::clone)
    }
}

fn median(data: &mut [usize]) -> String {
    if data.is_empty() {
        return "NA".into();
    }
    data.sort_unstable();
    let mid = data.len() / 2;
    ((data[mid] as f64 + data[(data.len() - 1) / 2] as f64) / 2.0).to_string()
}

fn flanks(index: &UceIndex, id: u32, seq: &[u8]) -> Option<(usize, usize, u32)> {
    let a = align_marker(index, seq, id, 64)?;
    let reference = &index.references[a.sequence as usize];
    if a.reference_start != 0
        || a.reference_end as usize != reference.bases.len()
        || a.identity() < 0.8
    {
        return None;
    }
    let (l, r) = (a.query_start as usize, seq.len() - a.query_end as usize);
    let (l, r) = if a.strand == 1 { (l, r) } else { (r, l) };
    Some((l, r, a.sequence / 2 + 1))
}

pub fn report(opt: &Options, samples: &[Sample]) -> Result<(), String> {
    let root = Path::new(&opt.output);
    let reference = Path::new(&opt.reference);
    let mut out=String::from("sample\treference_targets\taccepted_loci\trecovery_pct\tmedian_contig_bp\tnot_recovered\trejected_loci\tnear_tie_loci\trescue_net_bp\tmeasured_loci\tmedian_left_bp\tmedian_right_bp\tflanks_ge100\tflanks_ge250\tbilateral_loci\n");
    let mut detail = String::from("sample\tlocus\tpanel_record_1based\tleft_bp\tright_bp\n");
    let index = opt
        .flank_stats
        .then(|| opt.probes.get(reference))
        .transpose()?;
    let ids: BTreeMap<_, _> = index
        .into_iter()
        .flat_map(|i| i.loci.iter().enumerate())
        .map(|(id, l)| (l.name.as_str(), id as u32))
        .collect();
    let n = uce_filter_core::index::reference_paths(reference)?.len();
    if n == 0 {
        return Err("no UCE reference targets".into());
    }
    for sample in samples {
        let name = &sample.name;
        let dir = root.join(name);
        let summary = read_uce_summary(&dir.join("uce_assembly_summary.csv"))?;
        let mut lengths = Vec::new();
        let (mut rejected, mut ties) = (0usize, 0usize);
        let (mut left, mut right) = (Vec::new(), Vec::new());
        for (locus, row) in &summary.rows {
            if !uce_row_accepted(Some(row)) {
                if row
                    .get("auto_recruit_probe_gate_reason")
                    .is_some_and(|r| r == "near_tie_other_locus")
                {
                    ties += 1;
                }
                if row.get("rejection_reason").is_some_and(|r| !r.is_empty())
                    || row.get("low_quality").is_some_and(|q| q == "1")
                {
                    rejected += 1;
                }
                continue;
            }
            let length = row
                .get("selected_contig_length")
                .and_then(|x| x.parse::<usize>().ok())
                .ok_or_else(|| format!("invalid length for {name}/{locus}"))?;
            lengths.push(length);
            if let Some(i) = index {
                let seq =
                    first_fasta_sequence(&dir.join("results").join(format!("{locus}.fasta")))?
                        .ok_or_else(|| format!("empty {name}/{locus}"))?;
                if let Some((l, r, record)) = ids
                    .get(locus.as_str())
                    .and_then(|id| flanks(i, *id, seq.as_bytes()))
                {
                    left.push(l);
                    right.push(r);
                    detail.push_str(&format!("{name}\t{locus}\t{record}\t{l}\t{r}\n"));
                } else {
                    detail.push_str(&format!("{name}\t{locus}\tNA\tNA\tNA\n"))
                }
            }
        }
        let gain = if opt.rescue {
            let rescue = read_uce_summary(&dir.join("uce_rescue_summary.csv"))?;
            rescue
                .rows
                .values()
                .filter_map(|row| uce_number(Some(row), "length_delta"))
                .sum::<i64>()
                .to_string()
        } else {
            "NA".into()
        };
        let accepted = lengths.len();
        let pct = 100. * accepted as f64 / n as f64;
        let flank_cols = if index.is_some() {
            let count = |threshold: usize| {
                left.iter()
                    .chain(&right)
                    .filter(|&&v| v >= threshold)
                    .count()
            };
            let bilateral = left
                .iter()
                .zip(&right)
                .filter(|&(&l, &r)| l > 0 && r > 0)
                .count();
            let (a, b) = (count(100), count(250));
            format!(
                "{}\t{}\t{}\t{a}\t{b}\t{bilateral}",
                left.len(),
                median(&mut left),
                median(&mut right)
            )
        } else {
            "NA\tNA\tNA\tNA\tNA\tNA".into()
        };
        out.push_str(&format!(
            "{name}\t{n}\t{accepted}\t{pct:.4}\t{}\t{}\t{rejected}\t{ties}\t{gain}\t{flank_cols}\n",
            median(&mut lengths),
            n.saturating_sub(accepted)
        ));
    }
    if opt.flank_stats {
        checkpoint::atomic(&root.join("uce_flanks.tsv"), &detail)?;
    }
    checkpoint::atomic(&root.join("sample_summary.tsv"), &out)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn reverse_strand_keeps_reference_sides() {
        let path = env::temp_dir().join(format!("tipseek-{}-orientation.fa", std::process::id()));
        let reference = "GCATTAGGCTAACCTAGCGACATTTCGAGGATCGCGTAGCTAGCTAAGCT";
        fs::write(&path, format!(">target\n{reference}\n")).unwrap();
        let probes = Probes::default();
        let index = probes.get(&path).unwrap();
        assert!(std::ptr::eq(index, probes.get(&path).unwrap()));
        let seq = format!("{}{reference}{}", "A".repeat(100), "C".repeat(250));
        let reverse = uce_filter_core::index::reverse_complement(seq.as_bytes());
        assert_eq!(flanks(index, 0, seq.as_bytes()), Some((100, 250, 1)));
        assert_eq!(flanks(index, 0, &reverse), Some((100, 250, 1)));
        assert_eq!(flanks(index, 0, &reference.as_bytes()[12..]), None);
        fs::remove_file(path).unwrap();
    }
}
