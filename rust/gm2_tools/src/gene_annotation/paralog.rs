//! Flag divergent coding sequences with shared reference coordinates. This is
//! a review aid. Neither allelism nor orthology is determined from this test.
use super::{
    codon_aa,
    local_exons::{add_bases, Fragment},
};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Default, Debug)]
pub struct Screen {
    pub comparable_pairs: usize,
    pub flagged_pairs: usize,
    pub positions: BTreeSet<usize>,
    pub examples: Vec<Conflict>,
    pub scores: BTreeMap<String, CandidateScore>,
}

#[derive(Debug)]
pub struct CandidateScore {
    pub called: usize,
    pub matches: usize,
    pub disputed: usize,
    pub score: f64,
}

impl Screen {
    // Limit detail, never the search. Equivalent mismatch patterns share
    // one representative. BTreeMap traversal breaks exact ties by ID.
    fn record(&mut self, flag: Conflict) {
        const LIMIT: usize = 8;
        self.flagged_pairs += 1;
        self.positions.extend(flag.aa_differences.iter().copied());
        let rank = |x: &Conflict| (x.shared, x.aa_differences.len(), x.nt_differences);
        let list = &mut self.examples;
        if list.len() == LIMIT && rank(&list[LIMIT - 1]) >= rank(&flag) {
            return;
        }
        if let Some(i) = list
            .iter()
            .position(|f| f.aa_differences == flag.aa_differences)
        {
            if rank(&list[i]) >= rank(&flag) {
                return;
            }
            list.remove(i);
        }
        let i = list.partition_point(|f| rank(f) >= rank(&flag));
        list.insert(i, flag);
        list.truncate(LIMIT);
    }
}

#[derive(Debug)]
pub struct Conflict {
    pub first: String,
    pub second: String,
    pub start: usize,
    pub end: usize,
    pub shared: usize,
    pub nt_differences: usize,
    pub aa_differences: Vec<usize>,
}
#[derive(Default)]
pub(super) struct Calls<'a>(pub(super) BTreeMap<&'a str, BTreeMap<usize, [u8; 3]>>);
impl<'a> Calls<'a> {
    pub fn add(&mut self, id: &'a str, pos: usize, mask: [u8; 3]) {
        let c = self.0.entry(id).or_default().entry(pos).or_default();
        for (x, y) in c.iter_mut().zip(mask) {
            *x |= y;
        }
    }
    pub fn fragment(&mut self, id: &'a str, h: &Fragment) {
        for (i, c) in h.dna.as_bytes().as_chunks::<3>().0.iter().enumerate() {
            let mut mask = [0; 3];
            add_bases(&mut mask, c);
            self.add(id, h.target.start + i, mask);
        }
    }
    pub fn detect(self, backbone: &str) -> Screen {
        let mut rows = Vec::new();
        for (id, mut codons) in self.0 {
            codons.retain(|_, c| c.iter().all(|m| matches!(m, 1 | 2 | 4 | 8)));
            if codons.len() >= 10 {
                rows.push((id, codons));
            }
        }
        let mut flags = Screen::default();
        for (i, (first, a)) in rows.iter().enumerate() {
            for (second, b) in &rows[i + 1..] {
                let (small, big) = if a.len() < b.len() { (a, b) } else { (b, a) };
                if small.first_key_value().unwrap().0 > big.last_key_value().unwrap().0
                    || big.first_key_value().unwrap().0 > small.last_key_value().unwrap().0
                {
                    continue;
                }
                let mut shared = 0;
                let mut changes = 0;
                let mut aa = Vec::new();
                let mut start = usize::MAX;
                let mut end = 0;
                for (&t, x) in small {
                    let Some(y) = big.get(&t) else { continue };
                    shared += 1;
                    start = start.min(t);
                    end = t + 1;
                    if x == y {
                        continue;
                    }
                    changes += x.iter().zip(y).filter(|(a, b)| a != b).count();
                    let translate =
                        |c: &[u8; 3]| codon_aa(&c.map(|m| b"ACGT"[m.trailing_zeros() as usize]));
                    if translate(x) != translate(y) {
                        aa.push(t);
                    }
                }
                if shared < 10 {
                    continue;
                }
                flags.comparable_pairs += 1;
                if aa.len() >= 3 && aa.len() * 10 >= shared && changes >= 4 {
                    flags.record(Conflict {
                        first: first.to_string(),
                        second: second.to_string(),
                        start,
                        end,
                        shared,
                        nt_differences: changes,
                        aa_differences: aa,
                    });
                }
            }
        }
        // Descriptive ranking only. Shrink short matches toward zero and
        // penalize overlap with divergent copies. Never choose a winner here.
        for (id, codons) in rows {
            let called = codons.len();
            let matches = codons
                .iter()
                .filter(|(i, c)| {
                    let dna = c.map(|m| b"ACGT"[m.trailing_zeros() as usize]);
                    backbone.as_bytes().get(**i).copied() == Some(codon_aa(&dna) as u8)
                })
                .count();
            let disputed = codons
                .keys()
                .filter(|t| flags.positions.contains(t))
                .count();
            let score = 100.0 * matches as f64 / (called + 10) as f64 * (called - disputed) as f64
                / called as f64;
            flags.scores.insert(
                id.to_owned(),
                CandidateScore {
                    called,
                    matches,
                    disputed,
                    score,
                },
            );
        }
        flags
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bounded_examples_keep_all_pair_counts_and_positions() {
        let mut s = Screen::default();
        for i in 0..18 {
            s.record(Conflict {
                first: "a".into(),
                second: i.to_string(),
                start: 0,
                end: i + 10,
                shared: i + 10,
                nt_differences: 5,
                aa_differences: vec![0, 1, 2 + i / 2],
            });
        }
        assert_eq!(s.flagged_pairs, 18);
        assert_eq!(s.positions.len(), 11);
        assert_eq!(s.examples.len(), 8);
        assert_eq!(s.examples[0].shared, 27);
    }

    #[test]
    fn synonymous_codons_and_ambiguous_sites_do_not_count_as_protein_divergence() {
        let mut calls = Calls::default();
        for p in 0..14 {
            calls.add("a", p, [4, 2, 8]);
            calls.add("b", p, [4, 2, 2]);
            if p < 4 {
                calls.add("b", p, [1, 2, 2]);
            }
        }
        let screen = calls.detect("");
        assert_eq!(screen.comparable_pairs, 1);
        assert_eq!(screen.flagged_pairs, 0);
    }

    #[test]
    fn confidence_penalizes_short_and_disputed_placements() {
        let mut reads = Calls::default();
        for i in 0..20 {
            reads.add("long", i, [4, 2, 8]);
            if i < 10 {
                reads.add("short", i, [4, 2, 8]);
            }
            reads.add("other", i, if i < 4 { [1, 1, 1] } else { [4, 2, 8] });
        }
        let screen = reads.detect(&"A".repeat(20));
        assert_eq!(screen.scores["long"].disputed, 4);
        assert_eq!(screen.scores["long"].matches, 20);
        assert!(screen.scores["long"].score > screen.scores["short"].score);
        assert!(screen.scores["long"].score > screen.scores["other"].score);
    }
}
