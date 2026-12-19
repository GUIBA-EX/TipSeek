//! Independent, ungapped protein hits for otherwise unobserved coding positions.
//! All coordinates are half-open. A fragment makes no splice or linkage claim.
use super::{codon_aa, exon_recovery, reverse_complement, GeneModel, Interval, Strand};
use std::collections::{BTreeMap, HashMap};

const SEED: usize = 5;

#[derive(Clone, Debug)]
pub struct Fragment {
    pub candidate: String,
    pub strand: Strand,
    pub source: Interval,
    pub target: Interval,
    pub dna: String,
    pub method: &'static str,
    pub left_anchor_aa: usize,
    pub right_anchor_aa: usize,
    /// Method-specific donor, source protein, or observed splice dinucleotides.
    pub support_id: Option<String>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Hit {
    strand: Strand,
    source: Interval,
    target: Interval,
}

impl Hit {
    // Equal diagonal means the same nucleotide-to-codon correspondence.
    fn diagonal(&self) -> (Strand, i128) {
        let start = match self.strand {
            Strand::Forward => self.source.start as i128,
            Strand::Reverse => -(self.source.end as i128),
        };
        (self.strand, start - 3 * self.target.start as i128)
    }
}

// Require two exact, diverse anchors. Short fragments must match throughout.
// A 16-aa window may have a single internal substitution, never a stop or gap.
pub(super) fn informative(aa: &[u8]) -> bool {
    let mut letters = 0u32;
    for &b in aa {
        if !b"ACDEFGHIKLMNPQRSTVWY".contains(&b) {
            return false;
        }
        letters |= 1 << (b - b'A');
    }
    letters.count_ones() >= 5
}

// A compact prefix filter avoids a hash lookup for most unrelated words.
// Positive entries are always checked against the complete five-letter key.
pub(super) struct Index<'a> {
    protein: &'a [u8],
    seeds: HashMap<u64, Option<usize>>,
    present: [u64; 256],
}

fn key(seed: &[u8]) -> u64 {
    u64::from_le_bytes([seed[0], seed[1], seed[2], seed[3], seed[4], 0, 0, 0])
}

fn slot(key: u64) -> (usize, u64) {
    let code = key.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 50;
    ((code >> 6) as usize, 1u64 << (code & 63))
}

impl<'a> Index<'a> {
    pub(super) fn new(protein: &'a [u8]) -> Self {
        let mut seeds = HashMap::with_capacity(protein.len());
        let mut present = [0; 256];
        for (i, seed) in protein.windows(SEED).enumerate() {
            let k = key(seed);
            let (word, bit) = slot(k);
            present[word] |= bit;
            seeds.entry(k).and_modify(|p| *p = None).or_insert(Some(i));
        }
        Self {
            protein,
            seeds,
            present,
        }
    }

    pub(super) fn lookup(&self, seed: &[u8]) -> Option<usize> {
        let k = key(seed);
        let (word, bit) = slot(k);
        if self.present[word] & bit == 0 {
            return None;
        }
        self.unique_position(k)
    }

    // Filter contiguous windows first, then probe only the surviving keys.
    // Keep the query offset even for repeated seeds. The caller needs the
    // original order for rival-frame checks, including overlapping matches.
    pub(super) fn lookup_batch<'b>(
        &'b self,
        aa: &[u8],
        seeds: &'b mut Vec<(usize, u64)>,
    ) -> impl Iterator<Item = (usize, usize)> + 'b {
        seeds.clear();
        for (i, seed) in aa.windows(SEED).enumerate() {
            let k = key(seed);
            let (word, bit) = slot(k);
            if self.present[word] & bit != 0 {
                seeds.push((i, k));
            }
        }
        seeds
            .iter()
            .filter_map(|&(i, k)| Some((i, self.unique_position(k)?)))
    }

    fn unique_position(&self, k: u64) -> Option<usize> {
        self.seeds.get(&k).copied().flatten()
    }

    // Translate each frame once. Reuse the same scratch buffer for all six
    // frames and all candidates. No overlap tiles or peptide String allocations.
    fn scan(&self, dna: &str, strand: Strand, hits: &mut Vec<Hit>, aa: &mut Vec<u8>) {
        for frame in 0..3 {
            aa.clear();
            aa.extend(
                dna.as_bytes()[frame..]
                    .as_chunks::<3>()
                    .0
                    .iter()
                    .map(|codon| codon_aa(codon) as u8),
            );
            for i in 0..aa.len().saturating_sub(9) {
                let Some(q) = self.lookup(&aa[i..i + SEED]) else {
                    continue;
                };
                for len in [16, 10] {
                    let Some(window) = aa.get(i..i + len) else {
                        continue;
                    };
                    let Some(reference) = self.protein.get(q..q + len) else {
                        continue;
                    };
                    if self.lookup(&window[len - SEED..]) != Some(q + len - SEED)
                        || !informative(window)
                        || !informative(reference)
                        || window.iter().zip(reference).filter(|(a, b)| a != b).count()
                            > usize::from(len == 16)
                    {
                        continue;
                    }
                    let pos = frame + 3 * i;
                    let start = match strand {
                        Strand::Forward => pos,
                        Strand::Reverse => dna.len() - pos - 3 * len,
                    };
                    hits.push(Hit {
                        strand,
                        source: Interval {
                            start,
                            end: start + 3 * len,
                        },
                        target: Interval {
                            start: q,
                            end: q + len,
                        },
                    });
                    break;
                }
            }
        }
    }
}

// Coalesce overlapping windows on one diagonal, then reject every block in
// overlapping groups with incompatible coordinates, frames or orientations.
fn unique_blocks(mut hits: Vec<Hit>) -> Vec<Hit> {
    hits.sort_unstable_by_key(|h| (h.diagonal(), h.source));
    let mut blocks: Vec<Hit> = Vec::new();
    for h in hits {
        if let Some(last) = blocks
            .last_mut()
            .filter(|b| b.diagonal() == h.diagonal() && h.source.start < b.source.end)
        {
            last.source.end = last.source.end.max(h.source.end);
            last.target.start = last.target.start.min(h.target.start);
            last.target.end = last.target.end.max(h.target.end);
        } else {
            blocks.push(h);
        }
    }
    blocks.sort_unstable_by_key(|b| b.source);
    let mut clean = Vec::new();
    let mut i = 0;
    while i < blocks.len() {
        let mut end = blocks[i].source.end;
        let mut j = i + 1;
        while j < blocks.len() && blocks[j].source.start < end {
            end = end.max(blocks[j].source.end);
            j += 1;
        }
        if j == i + 1 {
            clean.push(blocks[i]);
        }
        i = j;
    }
    clean
}

pub(super) fn add_bases(masks: &mut [u8], dna: &[u8]) {
    for (mask, b) in masks.iter_mut().zip(dna) {
        *mask |= match b {
            b'A' => 1,
            b'C' => 2,
            b'G' => 4,
            b'T' => 8,
            _ => 15,
        };
    }
}

impl Hit {
    // Convert an oriented coding subinterval back to the original contig.
    fn slice(&self, from: usize, to: usize) -> Hit {
        let start = match self.strand {
            Strand::Forward => self.source.start + 3 * from,
            Strand::Reverse => self.source.end - 3 * to,
        };
        Hit {
            strand: self.strand,
            source: Interval {
                start,
                end: start + 3 * (to - from),
            },
            target: Interval {
                start: self.target.start + from,
                end: self.target.start + to,
            },
        }
    }
}

fn observed_base(b: u8) -> u8 {
    match b {
        1 => b'A',
        2 => b'C',
        4 => b'G',
        8 => b'T',
        _ => 0,
    }
}

// A single physical candidate must span the entire proposed addition and
// the validating flank(s). Overlapping bases are checked but never re-voted.
fn supplementary_blocks(
    hit: Hit,
    dna: &str,
    masks: &[u8],
    protein: &[u8],
    mut emit: impl FnMut(Hit, usize, usize, &'static str),
) {
    let len = hit.target.len();
    let region = &masks[3 * hit.target.start..3 * hit.target.end];
    if region.iter().all(|&b| b == 0) {
        return;
    }
    if region
        .iter()
        .zip(dna.bytes())
        .any(|(&m, b)| m != 0 && observed_base(m) != b)
    {
        return;
    }
    // A codon split by a splice or a conflict is never an anchor.
    let state = |i: usize| {
        let c = &region[3 * i..3 * i + 3];
        if c == [0; 3] {
            0
        } else if c.iter().all(|&v| v != 0) {
            1
        } else {
            2
        }
    };
    let mut i = 0;
    while i < len {
        if state(i) != 0 {
            i += 1;
            continue;
        }
        let from = i;
        while i < len && state(i) == 0 {
            i += 1;
        }
        let mut left = 0;
        while left < from && state(from - left - 1) == 1 {
            left += 1;
        }
        let mut right = 0;
        while i + right < len && state(i + right) == 1 {
            right += 1;
        }
        let gap = i - from;
        let method = if left >= SEED && right >= SEED && gap < 10 {
            "internal_gap"
        } else if left.max(right) >= SEED && gap >= SEED {
            "partial_overlap"
        } else {
            continue;
        };
        let part = hit.slice(from, i);
        // Novel sequence must independently encode the reference residues.
        // Keep synonymous sample bases, never reverse-translate a reference.
        let peptide = &protein[part.target.start..part.target.end];
        if dna.as_bytes()[3 * from..3 * i]
            .as_chunks::<3>()
            .0
            .iter()
            .map(|c| codon_aa(c) as u8)
            .eq(peptide.iter().copied())
        {
            emit(part, left, right, method);
        }
    }
}

pub(super) fn recover(
    protein: &str,
    models: &[GeneModel],
    candidates: &BTreeMap<String, String>,
    bases: &mut [u8],
) -> Vec<Fragment> {
    let mut fragments = Vec::new();
    if candidates.is_empty() || !bases.as_chunks::<3>().0.contains(&[0; 3]) {
        return fragments;
    }
    let index = Index::new(protein.as_bytes());
    let mut used = BTreeMap::<&str, Vec<Interval>>::new();
    for m in models.iter().filter(|m| exon_recovery::eligible(m)) {
        used.entry(&m.candidate_id)
            .or_default()
            .extend(m.exons.iter().map(|e| e.interval));
    }
    // Keep the original mask fixed across all candidates. No first-hit wins,
    // no voting by copy number and no credit for reference-derived bases.
    let mut added = vec![0u8; bases.len()];
    let mut partial = Vec::new();
    let mut aa = Vec::new();
    for (candidate, dna) in candidates {
        if dna.len() < 30 {
            continue;
        }
        let mut hits = Vec::new();
        index.scan(dna, Strand::Forward, &mut hits, &mut aa);
        index.scan(
            &reverse_complement(dna),
            Strand::Reverse,
            &mut hits,
            &mut aa,
        );
        let used_here = used.get(candidate.as_str());
        for hit in unique_blocks(hits) {
            let oriented = |h: Hit| {
                let raw = &dna[h.source.start..h.source.end];
                match h.strand {
                    Strand::Forward => raw.to_owned(),
                    Strand::Reverse => reverse_complement(raw),
                }
            };
            let overlaps = |h: Hit| {
                used_here.is_some_and(|regions| regions.iter().any(|r| r.overlap(h.source) > 0))
            };
            let range = 3 * hit.target.start..3 * hit.target.end;
            if bases[range.clone()].iter().all(|&b| b == 0) {
                if overlaps(hit) {
                    continue;
                }
                let seq = oriented(hit);
                add_bases(&mut added[range], seq.as_bytes());
                fragments.push(Fragment {
                    candidate: candidate.clone(),
                    strand: hit.strand,
                    source: hit.source,
                    target: hit.target,
                    dna: seq,
                    method: "independent",
                    left_anchor_aa: 0,
                    right_anchor_aa: 0,
                    support_id: None,
                });
            } else if bases[range].contains(&0) {
                supplementary_blocks(
                    hit,
                    &oriented(hit),
                    bases,
                    index.protein,
                    |part, left, right, method| {
                        if !overlaps(part) {
                            partial.push(Fragment {
                                candidate: candidate.clone(),
                                strand: part.strand,
                                source: part.source,
                                target: part.target,
                                dna: oriented(part),
                                method,
                                left_anchor_aa: left,
                                right_anchor_aa: right,
                                support_id: None,
                            });
                        }
                    },
                );
            }
        }
    }
    // Preserve all original calls and existing uncertainty. A partial hit
    // cannot supply its own anchors or overwrite independent local evidence.
    let mut extra = vec![0u8; bases.len()];
    for fragment in partial {
        let range = 3 * fragment.target.start..3 * fragment.target.end;
        if added[range.clone()].iter().all(|&x| x == 0) {
            add_bases(&mut extra[range], fragment.dna.as_bytes());
            fragments.push(fragment);
        }
    }
    for (slot, b) in added.iter_mut().zip(extra) {
        *slot |= b;
    }
    for (mask, extra) in bases.iter_mut().zip(added) {
        if *mask == 0 {
            *mask = extra;
        }
    }
    fragments
}

/// A separate pass for short, exact, splice-supported coding intervals.
/// A hit must be maximal, unique and wholly missing in the pre-pass mask.
pub(super) fn short_exons(
    protein: &str,
    models: &[GeneModel],
    candidates: &BTreeMap<String, String>,
    profile: &super::secondary::Profile,
    bases: &[u8],
    existing: &[Fragment],
) -> Vec<Fragment> {
    if profile.groups < 2 || !bases.windows(18).step_by(3).any(|chunk| chunk == [0; 18]) {
        return Vec::new();
    }
    let index = Index::new(protein.as_bytes());
    let mut used: BTreeMap<&str, Vec<Interval>> = BTreeMap::new();
    for m in models.iter().filter(|m| exon_recovery::eligible(m)) {
        used.entry(&m.candidate_id)
            .or_default()
            .extend(m.exons.iter().map(|e| e.interval));
    }
    for h in existing {
        used.entry(&h.candidate).or_default().push(h.source);
    }
    let mut out = Vec::new();
    let mut aa = Vec::new();
    for (id, raw) in candidates {
        if raw.len() < 22 {
            continue;
        }
        let mut hits = Vec::new();
        let rev = reverse_complement(raw);
        for (strand, dna) in [(Strand::Forward, raw), (Strand::Reverse, &rev)] {
            for f in 0..3 {
                aa.clear();
                aa.extend(
                    dna.as_bytes()[f..]
                        .as_chunks::<3>()
                        .0
                        .iter()
                        .map(|c| codon_aa(c) as u8),
                );
                for i in 0..aa.len().saturating_sub(5) {
                    let Some(q) = index.lookup(&aa[i..i + SEED]) else {
                        continue;
                    };
                    if q > 0 && i > 0 && aa[i - 1] == index.protein[q - 1] {
                        continue;
                    }
                    let len = aa[i..]
                        .iter()
                        .zip(&index.protein[q..])
                        .take(10)
                        .take_while(|(a, b)| a == b)
                        .count();
                    if !(6..=9).contains(&len)
                        || !informative(&aa[i..i + len])
                        || !profile.conserved(q, &aa[i..i + len])
                        || !bases[3 * q..3 * (q + len)].iter().all(|&x| x == 0)
                    {
                        continue;
                    }
                    let a = f + i * 3;
                    let b = a + 3 * len;
                    let acceptor = a >= 2 && dna.get(a - 2..a) == Some("AG");
                    let donor = dna.get(b..b + 2) == Some("GT");
                    if !(acceptor && donor || len >= 8 && (acceptor || donor)) {
                        continue;
                    }
                    let start = if strand == Strand::Forward {
                        a
                    } else {
                        raw.len() - b
                    };
                    let source = Interval {
                        start,
                        end: start + 3 * len,
                    };
                    if used
                        .get(id.as_str())
                        .is_some_and(|v| v.iter().any(|u| u.overlap(source) > 0))
                    {
                        continue;
                    }
                    hits.push(Hit {
                        strand,
                        source,
                        target: Interval {
                            start: q,
                            end: q + len,
                        },
                    });
                }
            }
        }
        for h in unique_blocks(hits) {
            if h.target.len() > 9 {
                continue;
            }
            let (dna, a) = if h.strand == Strand::Forward {
                (raw, h.source.start)
            } else {
                (&rev, raw.len() - h.source.end)
            };
            let b = a + h.source.len();
            let splice = match (
                a >= 2 && dna.get(a - 2..a) == Some("AG"),
                dna.get(b..b + 2) == Some("GT"),
            ) {
                (true, true) => "AG_GT",
                (true, false) => "AG_only",
                (false, true) => "GT_only",
                _ => continue,
            };
            out.push(Fragment {
                candidate: id.clone(),
                strand: h.strand,
                source: h.source,
                target: h.target,
                dna: dna[a..b].to_owned(),
                method: "short_exon",
                left_anchor_aa: 0,
                right_anchor_aa: 0,
                support_id: Some(splice.into()),
            });
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::super::exon_recovery::reconstruct_with_candidates;
    use super::*;
    // MAEFGWKPVT and YLQDSNCIRH
    const LEFT: &str = "ATGGCTGAATTTGGTTGGAAACCTGTTACT";
    const RIGHT: &str = "TATTTACAAGATTCTAATTGTATTCGTCAT";
    const PROTEIN: &str = "MAEFGWKPVTYLQDSNCIRH";

    fn call(protein: &str, dna: &[&str]) -> exon_recovery::ScoSequence {
        let references = BTreeMap::from([("ref".to_string(), protein.to_string())]);
        let candidates = dna
            .iter()
            .enumerate()
            .map(|(i, d)| (i.to_string(), d.to_string()))
            .collect();
        reconstruct_with_candidates(&[], &references, None, &candidates).unwrap()
    }

    #[test]
    fn six_frame_search_recovers_both_strands_with_no_whole_gene_model() {
        let raw = format!("{}{LEFT}{}{RIGHT}", "N".repeat(99), "N".repeat(120_001));
        let reverse = reverse_complement(&raw);
        for s in [&raw, &reverse] {
            let result = call("MAEFGWKPVTGGGYLQDSNCIRH", &[s]);
            assert_eq!(result.sequence, format!("{LEFT}NNNNNNNNN{RIGHT}"));
            assert_eq!(result.local_fragments.len(), 2);
            assert_eq!(result.missing_nt, 9);
            assert_eq!(result.projected_models, 0);
            for hit in result.local_fragments {
                let observed = &s[hit.source.start..hit.source.end];
                if hit.strand == Strand::Forward {
                    assert_eq!(observed, hit.dna);
                } else {
                    assert_eq!(reverse_complement(observed), hit.dna);
                }
            }
        }
    }

    #[test]
    fn disagreement_is_masked_without_majority_or_reference_fill() {
        let other = LEFT.replace("GCT", "GCC");
        let r = call(PROTEIN, &[LEFT, LEFT, &other, RIGHT]);
        assert_eq!(r.sequence, format!("ATGGCN{}{RIGHT}", &LEFT[6..]));
        assert_eq!((r.missing_nt, r.conflict_nt), (0, 1));
        assert_eq!(r.mask_intervals[0].reason, "base_conflict");
        assert_eq!(r.mask_intervals[0].start, 5);
    }

    #[test]
    fn repeats_stops_low_complexity_and_short_hits_are_not_evidence() {
        for (protein, dna) in [
            ("MAEFGWKPVTMAEFGWKPVT", LEFT),
            ("AAAAAAAAAA", "GCTGCTGCTGCTGCTGCTGCTGCTGCTGCT"),
            (PROTEIN, "ATGGCTGAATTTGGTTAGAAACCTGTTACT"),
            (PROTEIN, &LEFT[0..27]),
        ] {
            let r = call(protein, &[dna]);
            assert_eq!(r.missing_nt, protein.len() * 3);
            assert!(r.local_fragments.is_empty());
        }
    }

    #[test]
    fn internal_substitution_keeps_sample_dna_and_overlapping_windows_do_not_vote() {
        let dna = format!("{LEFT}{RIGHT}").replace("AAA", "CGT");
        let r = call(PROTEIN, &[&dna]);
        assert_eq!(r.sequence, dna);
        assert_eq!(r.local_fragments.len(), 1);
    }

    #[test]
    fn existing_calls_and_conflicts_are_never_overwritten() {
        let candidates = BTreeMap::from([("a".into(), LEFT.to_owned())]);
        for value in [1, 3, 16] {
            let mut masks = vec![0; PROTEIN.len() * 3];
            masks[6] = value;
            let initial = masks.clone();
            assert!(recover(PROTEIN, &[], &candidates, &mut masks).is_empty());
            assert_eq!(initial, masks);
        }
    }

    #[test]
    fn competing_frames_are_rejected_as_a_group() {
        let mut h = Hit {
            strand: Strand::Forward,
            source: Interval { start: 0, end: 30 },
            target: Interval { start: 0, end: 10 },
        };
        let first = h;
        h.source = Interval { start: 1, end: 31 };
        assert!(unique_blocks(vec![first, h]).is_empty());
        h.strand = Strand::Reverse;
        assert!(unique_blocks(vec![first, h]).is_empty());
    }
    #[test]
    fn rescue_adds_only_missing_codons_on_either_strand() {
        let dna = format!("{LEFT}{RIGHT}");
        for (start, end, method) in [
            (0, 10, "partial_overlap"),
            (10, 20, "partial_overlap"),
            (5, 14, "internal_gap"),
            (12, 13, "internal_gap"),
        ] {
            for rev in [false, true] {
                let s = if rev {
                    reverse_complement(&dna)
                } else {
                    dna.clone()
                };
                let candidates = BTreeMap::from([("a".into(), format!("NN{s}NNN"))]);
                let mut truth = vec![0; dna.len()];
                add_bases(&mut truth, dna.as_bytes());
                let mut masks = truth.clone();
                masks[3 * start..3 * end].fill(0);
                let hits = recover(PROTEIN, &[], &candidates, &mut masks);
                assert_eq!(hits.len(), 1);
                let h = &hits[0];
                assert_eq!(h.method, method);
                assert_eq!(h.target, Interval { start, end });
                assert_eq!(h.source.start, 2 + 3 * if rev { 20 - end } else { start });
                assert_eq!((h.left_anchor_aa, h.right_anchor_aa), (start, 20 - end));
                assert_eq!(h.dna, dna[3 * start..3 * end]);
                assert_eq!(masks, truth);
            }
        }
    }

    #[test]
    fn overlap_requires_matching_anchors_and_preserves_ambiguity() {
        let dna = format!("{LEFT}{RIGHT}");
        let candidates = BTreeMap::from([("a".into(), dna.clone())]);
        for (known, index, value) in [(4, 0, 1), (10, 5, 2), (10, 5, 3), (10, 5, 16), (16, 0, 1)] {
            let mut masks = vec![0; dna.len()];
            add_bases(&mut masks[..known * 3], dna.as_bytes());
            masks[index] = value;
            let original = masks.clone();
            assert!(recover(PROTEIN, &[], &candidates, &mut masks).is_empty());
            assert_eq!(masks, original);
        }
        let mut masks = vec![0; dna.len()];
        add_bases(&mut masks[30..], RIGHT.as_bytes());
        let candidates = BTreeMap::from([
            ("a".into(), dna.clone()),
            ("b".into(), dna.replace("GCT", "GCC")),
        ]);
        let hits = recover(PROTEIN, &[], &candidates, &mut masks);
        assert_eq!(hits.len(), 2);
        assert_eq!(masks[5], 8 | 2);
    }

    #[test]
    fn supplementary_hit_does_not_supersede_independent_or_create_anchors() {
        let dna = format!("{LEFT}{RIGHT}");
        let candidates =
            BTreeMap::from([("a".into(), dna), ("b".into(), LEFT.replace("GCT", "GCC"))]);
        let mut masks = vec![0; 60];
        add_bases(&mut masks[30..], RIGHT.as_bytes());
        let hits = recover(PROTEIN, &[], &candidates, &mut masks);
        assert_eq!(hits.len(), 1);
        assert_eq!(hits[0].method, "independent");
        assert_eq!(masks[5], 2);
    }
}
