//! A reference-centred protein alignment, restricted to backbone columns.
//! Gaps, uncertain placements and insertions do not vote for a residue.
use super::{
    codon_aa, exon_recovery::codon_coordinates, local_exons::Fragment, reverse_complement,
    GeneModel, Interval, Strand,
};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Default)]
pub(super) struct Profile {
    pub guide: Option<super::reference_check::Guide>,
    pub rows: BTreeMap<String, Vec<Option<usize>>>,
    // Count a five-residue peptide once per reference group, not once
    // per alignment, model or reading frame.
    windows: Vec<Vec<([u8; 5], usize)>>,
    pub groups: usize,
    pub supplied: bool,
}

pub(super) fn group(id: &str) -> &str {
    if let Some((key, n)) = id.rsplit_once("__auto") {
        if !key.is_empty() && matches!(n, "1" | "2" | "3" | "4" | "5" | "6") {
            return key;
        }
    }
    id
}

impl Profile {
    pub fn build(
        proteins: &BTreeMap<String, String>,
        reference: &str,
        mut rows: BTreeMap<String, Vec<Option<usize>>>,
        supplied: Option<&BTreeMap<String, String>>,
    ) -> Result<Self, String> {
        let backbone = &proteins[reference];
        if let Some(msa) = supplied {
            let center = msa.get(reference).ok_or("missing aligned backbone")?;
            if msa.len() != proteins.len() {
                return Err("incomplete protein alignment".into());
            }
            let mut pos = 0;
            let cols: Vec<_> = center
                .bytes()
                .map(|b| {
                    if b == b'-' {
                        None
                    } else {
                        pos += 1;
                        Some(pos - 1)
                    }
                })
                .collect();
            for (id, seq) in msa {
                if seq.len() != center.len()
                    || !seq.is_ascii()
                    || proteins.get(id) != Some(&seq.replace('-', ""))
                {
                    return Err("inconsistent aligned protein row".into());
                }
                // A supplied MSA can exclude a column, but cannot turn a
                // tie in the pairwise alignment into a certified placement.
                if let Some(row) = rows.get_mut(id) {
                    for (slot, t) in row.iter_mut().zip(
                        seq.bytes()
                            .zip(&cols)
                            .filter_map(|(b, t)| (b != b'-').then_some(t)),
                    ) {
                        if *slot != *t {
                            *slot = None;
                        }
                    }
                }
            }
        }
        let mut windows = vec![Vec::<([u8; 5], usize)>::new(); backbone.len()];
        let mut groups = BTreeSet::new();
        for (id, row) in &rows {
            if !row.iter().any(Option::is_some) || !groups.insert(group(id)) {
                continue;
            }
            let aa = proteins[id].as_bytes();
            for (i, w) in row.windows(5).enumerate() {
                let Some(t) = w[0] else { continue };
                if !w.iter().enumerate().all(|(j, x)| *x == Some(t + j)) {
                    continue;
                }
                let key: [u8; 5] = aa[i..i + 5].try_into().unwrap();
                if !key.iter().all(|b| b"ACDEFGHIKLMNPQRSTVWY".contains(b)) {
                    continue;
                }
                let col = &mut windows[t];
                if let Some((_, n)) = col.iter_mut().find(|(p, _)| *p == key) {
                    *n += 1;
                } else {
                    col.push((key, 1));
                }
            }
        }
        let groups = groups.len();
        Ok(Self {
            guide: None,
            rows,
            windows,
            groups,
            supplied: supplied.is_some(),
        })
    }

    pub fn support(&self, t: usize, peptide: &[u8]) -> usize {
        self.windows
            .get(t)
            .and_then(|w| w.iter().find(|(k, _)| k == peptide))
            .map_or(0, |(_, n)| *n)
    }

    // Each successive five-residue window needs support from at least two rows.
    pub fn conserved(&self, t: usize, peptide: &[u8]) -> bool {
        self.groups >= 2
            && peptide
                .windows(5)
                .enumerate()
                .all(|(i, w)| self.support(t + i, w) >= 2)
    }

    pub fn project(
        &self,
        model: &GeneModel,
        primary: &[Option<usize>],
        dna: &str,
        hits: &mut Vec<Fragment>,
    ) {
        if self.groups < 3 {
            return;
        }
        let Some(row) = self.rows.get(&model.protein_id) else {
            return;
        };
        let Some(offsets) = model.query_cds_offsets.as_ref() else {
            return;
        };
        let Some(protein) = model.protein.as_ref() else {
            return;
        };
        for (i, w) in offsets.windows(5).enumerate() {
            let q = model.query_interval_aa.start + i;
            if primary.get(q + 2) != Some(&None) {
                continue;
            }
            let Some(cols) = row.get(q..q + 5) else {
                continue;
            };
            let (Some(t), Some(offset)) = (cols[0], w[0]) else {
                continue;
            };
            if offset % 3 != 0
                || !(0..5).all(|k| cols[k] == Some(t + k) && w[k] == Some(offset + 3 * k))
            {
                continue;
            }
            let Some(aa) = protein.as_bytes().get(offset / 3..offset / 3 + 5) else {
                continue;
            };
            if self.support(t, aa) < 3
                || aa
                    .iter()
                    .fold(0u32, |m, b| m | 1 << (b - b'A'))
                    .count_ones()
                    < 4
            {
                continue;
            }
            let (Some(first), Some(last)) = (
                codon_coordinates(model, offset),
                codon_coordinates(model, offset + 12),
            ) else {
                continue;
            };
            if first[0].abs_diff(last[2]) != 14 {
                continue;
            }
            let a = first[0].min(last[2]);
            let Some(raw) = dna.get(a..a + 15) else {
                continue;
            };
            let oriented = match model.strand {
                Strand::Forward => raw.to_string(),
                Strand::Reverse => reverse_complement(raw),
            };
            if model.cds.get(offset..offset + 15) != Some(oriented.as_str())
                || !oriented
                    .as_bytes()
                    .as_chunks::<3>()
                    .0
                    .iter()
                    .map(|c| codon_aa(c) as u8)
                    .eq(aa.iter().copied())
            {
                continue;
            }
            hits.push(Fragment {
                candidate: model.candidate_id.clone(),
                strand: model.strand,
                source: Interval {
                    start: a + 6,
                    end: a + 9,
                },
                target: Interval {
                    start: t + 2,
                    end: t + 3,
                },
                dna: oriented[6..9].to_owned(),
                method: if self.supplied {
                    "msa_supplied"
                } else {
                    "msa_star"
                },
                left_anchor_aa: 2,
                right_anchor_aa: 2,
                support_id: Some(model.protein_id.clone()),
            });
        }
    }
}

pub(super) fn filter(
    mut hits: Vec<Fragment>,
    bases: &[u8],
    candidates: &BTreeMap<String, String>,
) -> Vec<Fragment> {
    // Require two observed codons immediately outside each end of a
    // short missing run. Never use another proposal to create an anchor.
    hits.retain(|h| {
        let t = h.target.start * 3;
        if bases[t..t + 3] != [0; 3] {
            return false;
        }
        let (mut lo, mut hi) = (t, t + 3);
        while lo >= 3 && t - lo < 27 && bases[lo - 3..lo] == [0; 3] {
            lo -= 3;
        }
        while hi + 3 <= bases.len() && hi - t < 30 && bases[hi..hi + 3] == [0; 3] {
            hi += 3;
        }
        if hi - lo > 27 || lo < 6 || hi + 6 > bases.len() {
            return false;
        }
        let left = t - lo + 6;
        let right = hi - t + 3;
        let (before, after) = if h.strand == Strand::Forward {
            (left, right)
        } else {
            (right, left)
        };
        let Some(start) = h.source.start.checked_sub(before) else {
            return false;
        };
        let Some(raw) = candidates[&h.candidate].get(start..h.source.end + after) else {
            return false;
        };
        let seq = if h.strand == Strand::Reverse {
            reverse_complement(raw)
        } else {
            raw.to_owned()
        };
        let anchor = |known: &[u8], observed: &[u8]| {
            let mut mask = [0; 6];
            super::local_exons::add_bases(&mut mask, observed);
            mask.iter().all(|m| m.is_power_of_two()) && known == mask
        };
        anchor(&bases[lo - 6..lo], &seq.as_bytes()[..6])
            && anchor(&bases[hi..hi + 6], &seq.as_bytes()[seq.len() - 6..])
    });
    super::exon_recovery::unique_fragments(hits)
}
