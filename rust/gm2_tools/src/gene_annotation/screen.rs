//! Cheap protein screen exclusively for newly rescued, nucleotide-unanchored
//! graph components. A 10-aa ungapped window with >=8 matches is sufficient.
//! This is candidate screening, never model acceptance.
use super::{fast_codon, reverse_complement};

pub struct ProteinScreen<'a> {
    proteins: Vec<&'a [u8]>,
    offsets: Vec<usize>,
    seeds: Seeds,
}

enum Seeds {
    Compact(Vec<(u32, u32)>),
    Wide(Vec<(usize, usize)>),
}

#[derive(Default)]
pub struct ScreenScratch {
    aa: Vec<u8>,
    reverse: Vec<u8>,
    profile: bool,
    translate: std::time::Duration,
    lookup: std::time::Duration,
}

impl ScreenScratch {
    pub fn new(profile: bool) -> Self {
        Self {
            profile,
            ..Self::default()
        }
    }
    pub fn times(&self) -> (std::time::Duration, std::time::Duration) {
        (self.translate, self.lookup)
    }
}
// The low five bits are distinct for A-Z. Verify the actual triplet
// after probing so nonstandard letters cannot introduce a false match.
fn bucket(seed: &[u8]) -> usize {
    ((seed[0] as usize & 31) << 10) | ((seed[1] as usize & 31) << 5) | (seed[2] as usize & 31)
}

fn informative(window: &[u8]) -> bool {
    !window.contains(&b'X')
        && !window.contains(&b'*')
        && window
            .iter()
            .fold(0u32, |mask, &b| mask | (1 << (b - b'A')))
            .count_ones()
            >= 4
}
impl<'a> ProteinScreen<'a> {
    pub fn new(proteins: impl Iterator<Item = &'a str>) -> Self {
        let proteins: Vec<_> = proteins.map(str::as_bytes).collect();
        let mut offsets = vec![0usize; (1 << 15) + 1];
        for protein in &proteins {
            // Include short references even when no 10-aa window exists.
            for seed in protein.windows(3) {
                offsets[bucket(seed) + 1] += 1;
            }
        }
        for i in 1..offsets.len() {
            offsets[i] += offsets[i - 1];
        }
        let n = offsets[offsets.len() - 1];
        let mut seeds = if u32::try_from(proteins.len()).is_ok()
            && proteins.iter().all(|p| u32::try_from(p.len()).is_ok())
        {
            Seeds::Compact(vec![(0, 0); n])
        } else {
            Seeds::Wide(vec![(0, 0); n])
        };
        // Fill backwards to preserve protein and position order in each bucket.
        for (id, protein) in proteins.iter().enumerate().rev() {
            for (pos, seed) in protein.windows(3).enumerate().rev() {
                let end = &mut offsets[bucket(seed) + 1];
                *end -= 1;
                match &mut seeds {
                    Seeds::Compact(v) => v[*end] = (id as u32, pos as u32),
                    Seeds::Wide(v) => v[*end] = (id, pos),
                }
            }
        }
        offsets.rotate_left(1);
        *offsets.last_mut().unwrap() = n;
        Self {
            proteins,
            seeds,
            offsets,
        }
    }
    fn matches(&self, word: &[u8]) -> impl Iterator<Item = (usize, usize)> + '_ {
        let b = bucket(word);
        (self.offsets[b]..self.offsets[b + 1]).map(|i| match &self.seeds {
            Seeds::Compact(v) => (v[i].0 as usize, v[i].1 as usize),
            Seeds::Wide(v) => v[i],
        })
    }
    fn protein_supported(&self, target: &[u8]) -> bool {
        if target.len() < 10 {
            return false;
        }
        for (pos, seed) in target.windows(3).enumerate() {
            for (id, qpos) in self.matches(seed) {
                let protein = self.proteins[id];
                if &protein[qpos..qpos + 3] != seed {
                    continue;
                }
                // Only the previous seven positions on this diagonal can
                // share a ten-residue window. A passing window is informative,
                // so all of its triplets would have been indexed.
                let Some(delta) = (1..=7.min(pos).min(qpos))
                    .find(|&d| target[pos - d..pos - d + 3] == protein[qpos - d..qpos - d + 3])
                else {
                    continue;
                };
                for back in delta..=7.min(pos).min(qpos) {
                    let Some(query) = protein.get(qpos - back..qpos - back + 10) else {
                        continue;
                    };
                    let Some(window) = target.get(pos - back..pos - back + 10) else {
                        continue;
                    };
                    if window.iter().zip(query).filter(|(a, b)| a == b).count() >= 8
                        && informative(window)
                        && informative(query)
                    {
                        return true;
                    }
                }
            }
        }
        false
    }
    /// Screening only for observed 30-59 nt candidates independently supported
    /// by reads. Exact informative eight-residue anchors must have one placement
    /// per reference and agree on the sample strand/frame. No model is accepted here.
    pub fn supports_read_backed_short(&self, dna: &str, count: usize, covered: usize) -> bool {
        count >= 2 && covered == dna.len() && self.supports_short_exact(dna)
    }

    pub fn supports_short_exact(&self, dna: &str) -> bool {
        if !(30..60).contains(&dna.len()) || !dna.bytes().all(|b| b"ACGT".contains(&b)) {
            return false;
        }
        let reverse = reverse_complement(dna);
        let mut orientation = None;
        // A short candidate has at most 19 translated residues per frame.
        let mut translated = [0; 19];
        let mut diagonals = std::collections::HashMap::new();
        for (strand, oriented) in [dna, reverse.as_str()].into_iter().enumerate() {
            for frame in 0..3 {
                let codons = oriented.as_bytes()[frame..].as_chunks::<3>().0.iter();
                let aa = &mut translated[..codons.len()];
                for (residue, codon) in aa.iter_mut().zip(codons) {
                    *residue = fast_codon(codon);
                }
                diagonals.clear();
                for (start, word) in aa.windows(8).enumerate() {
                    if !super::local_exons::informative(word) {
                        continue;
                    }
                    for (id, qpos) in self.matches(word) {
                        if self.proteins[id].get(qpos..qpos + 8) != Some(word) {
                            continue;
                        }
                        let d = qpos as isize - start as isize;
                        if diagonals.insert(id, d).is_some_and(|old| old != d)
                            || orientation.is_some_and(|old| old != (strand, frame))
                        {
                            return false;
                        }
                        orientation = Some((strand, frame));
                    }
                }
            }
        }
        orientation.is_some()
    }

    pub fn supports(&self, dna: &str) -> bool {
        self.supports_with(dna, &mut ScreenScratch::default())
    }

    pub fn supports_with(&self, dna: &str, scratch: &mut ScreenScratch) -> bool {
        if dna.len() < 30 {
            return false;
        }
        let ScreenScratch {
            aa,
            reverse,
            profile,
            translate,
            lookup,
        } = scratch;
        let mut scan = |strand: &[u8]| {
            (0..3).any(|frame| {
                let start = profile.then(std::time::Instant::now);
                aa.clear();
                aa.extend(
                    strand[frame..]
                        .as_chunks::<3>()
                        .0
                        .iter()
                        .map(|codon| fast_codon(codon)),
                );
                if let Some(start) = start {
                    *translate += start.elapsed();
                }
                let start = profile.then(std::time::Instant::now);
                let hit = self.protein_supported(aa);
                if let Some(start) = start {
                    *lookup += start.elapsed();
                }
                hit
            })
        };
        if scan(dna.as_bytes()) {
            return true;
        }
        reverse.clear();
        reverse.extend(dna.bytes().rev().map(|b| super::complement(b) as u8));
        scan(reverse)
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn compact_and_wide_triplets_keep_occurrence_order() {
        let mut index = ProteinScreen::new(["AAAA", "CG", "AAA", "ZZZ"].into_iter());
        let expected = [(0, 0), (0, 1), (2, 0)];
        assert_eq!(index.matches(b"AAA").collect::<Vec<_>>(), expected);
        let Seeds::Compact(entries) = index.seeds else {
            panic!("unexpected wide index")
        };
        index.seeds = Seeds::Wide(
            entries
                .into_iter()
                .map(|(id, pos)| (id as usize, pos as usize))
                .collect(),
        );
        assert_eq!(index.matches(b"AAA").collect::<Vec<_>>(), expected);
        assert_eq!(index.matches(b"ZZZ").collect::<Vec<_>>(), [(3, 0)]);
        assert_eq!(index.matches(b"XXX").count(), 0);
    }

    #[test]
    fn scratch_preserves_results_across_strands_and_lengths() {
        let index = ProteinScreen::new(["MALWQRSNDE"].into_iter());
        let mut buffer = ScreenScratch::new(true);
        let hit = "ATGGCTCTGTGGCAGCGTTCTAATGATGAA";
        for seq in [
            reverse_complement(hit),
            "C".repeat(512),
            hit.into(),
            "A".into(),
            "N".repeat(64),
        ] {
            assert_eq!(index.supports_with(&seq, &mut buffer), index.supports(&seq));
        }
    }

    #[test]
    fn indexed_screen_matches_exhaustive_windows() {
        let proteins = [
            "GGMAWLFNQRYD*ACDEFGHIKL",
            "GGMALWQRSNDE",
            "MALWQRSNDE",
            "AAAAACCCCDDDD",
        ];
        let index = ProteinScreen::new(proteins.into_iter());
        for source in proteins {
            for a in 0..source.len() {
                for b in a..source.len() {
                    let mut target = source.as_bytes().to_vec();
                    target[a] = b'X';
                    target[b] = b'T';
                    let expected = target.windows(10).any(|w| {
                        informative(w)
                            && proteins.iter().any(|p| {
                                p.as_bytes().windows(10).any(|q| {
                                    informative(q)
                                        && q.iter().zip(w).filter(|(x, y)| x == y).count() >= 8
                                })
                            })
                    });
                    assert_eq!(
                        index.protein_supported(&target),
                        expected,
                        "{source} {a} {b}"
                    );
                }
            }
        }
    }

    #[test]
    fn short_anchors_can_use_different_offsets_in_different_references() {
        let dna = "TAAATGAAAGCTTGGGATGTTTTTCCTTAA";
        let screen = ProteinScreen::new(["MKAWDVFP", "XMKAWDVFPX"].into_iter());
        assert!(screen.supports_short_exact(dna));
        assert!(!screen.supports_short_exact(&dna[..29]));
        assert!(!screen.supports_short_exact(&dna.repeat(2)));
        let conflict = ProteinScreen::new(["MKAWDVFP", "MKAWDVFPMKAWDVFP"].into_iter());
        assert!(!conflict.supports_short_exact(dna));
    }

    #[test]
    fn short_screen_requires_exact_unique_anchor_and_independent_full_coverage() {
        let dna = "TAAATGAAAGCTTGGGATGTTTTTCCTTAA";
        let screen = ProteinScreen::new(std::iter::once("GGMKAWDVFPHH"));
        assert!(!screen.supports(dna));
        assert!(screen.supports_read_backed_short(dna, 2, dna.len()));
        assert!(screen.supports_read_backed_short(&reverse_complement(dna), 2, dna.len()));
        assert!(!screen.supports_read_backed_short(dna, 1, dna.len()));
        assert!(!screen.supports_read_backed_short(dna, 2, dna.len() - 1));
        assert!(!screen.supports_short_exact(&dna.replace("ATG", "ANG")));
        assert!(!ProteinScreen::new(std::iter::once("MKAWDVFPMKAWDVFP")).supports_short_exact(dna));
        assert!(!ProteinScreen::new(std::iter::once("MMMMMMMM"))
            .supports_short_exact(&"ATG".repeat(10)));
    }
    #[test]
    fn every_two_substitution_pattern_in_a_short_exon_passes() {
        let protein = "MALWQRSNDE";
        let index = ProteinScreen::new(std::iter::once(protein));
        for a in 0..10 {
            for b in a + 1..10 {
                let mut target = protein.as_bytes().to_vec();
                target[a] = b'G';
                target[b] = b'G';
                assert!(index.protein_supported(&target), "{a},{b}");
            }
        }
        assert!(!index.protein_supported(b"MALGGGGGGG"));
        assert!(!index.protein_supported(b"MALWQRSND"));
        assert!(!ProteinScreen::new(std::iter::once("QQQQQQQQQQ")).protein_supported(b"QQQQQQQQQQ"));
    }
    #[test]
    fn six_frame_screen_preserves_reverse_coding_fragments() {
        let dna = "ATGGCTCTGTGGCAGCGTTCTAATGATGAA";
        let index = ProteinScreen::new(std::iter::once("MALWQRSNDE"));
        assert!(index.supports(dna));
        assert!(index.supports(&format!("A{}TT", reverse_complement(dna))));
        assert!(!index.supports(&"C".repeat(120)));
    }
}
