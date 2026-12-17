//! Candidate groups are hypotheses, not confirmed orthologues. Only decide
//! between divergent, directly comparable groups, never across an uncovered gap.
use super::codon_aa;
use std::collections::{BTreeMap, BTreeSet};

type Codon = [u8; 3];
type Row = BTreeMap<usize, Codon>;
#[derive(Default, Debug)]
pub struct Plan {
    pub guide: Option<super::reference_check::Guide>,
    evidence: Evidence,
    pub groups: Vec<Vec<String>>,
    pub sites: Vec<Site>,
}
#[derive(Debug)]
pub struct Site {
    pub pos: usize,
    pub choices: Vec<(usize, Codon)>,
    pub winner: Option<usize>,
    pub margin: i32,
    pub added: usize,
    pub support: [usize; 2],
    pub proposed: Option<usize>,
    pub nearby_rival: bool,
    pub context_veto: bool,
    footprint: Option<(usize, [u8; 18])>,
}

fn overlap(a: &Row, b: &Row) -> (usize, usize, usize) {
    let (a, b) = if a.len() < b.len() { (a, b) } else { (b, a) };
    let (mut shared, mut nt, mut aa) = (0, 0, 0);
    for (q, x) in a {
        if let Some(y) = b.get(q) {
            shared += 1;
            if x != y {
                nt += x.iter().zip(y).filter(|(a, b)| a != b).count();
                aa += usize::from(codon_aa(x) != codon_aa(y));
            }
        }
    }
    (shared, nt, aa)
}

// DP forward and reverse scores. A switch costs four reference matches.
// A gap in the set of active candidates breaks the linkage between layers.
fn pass(layers: &[Site], protein: &[u8], reverse: bool) -> Vec<Vec<i32>> {
    let mut result = vec![Vec::new(); layers.len()];
    let mut prev = BTreeMap::new();
    for step in 0..layers.len() {
        let i = if reverse {
            layers.len() - 1 - step
        } else {
            step
        };
        let h = &layers[i];
        let best = prev.values().copied().max().unwrap_or(0);
        let linked = h.choices.iter().any(|(g, _)| prev.contains_key(g));
        let mut next = BTreeMap::new();
        for (g, c) in &h.choices {
            let before = if linked {
                prev.get(g).copied().unwrap_or(best - 4).max(best - 4)
            } else {
                0
            };
            result[i].push(before);
            next.insert(*g, before + i32::from(codon_aa(c) as u8 == protein[h.pos]));
        }
        prev = next;
    }
    result
}

fn decide(layers: &mut [Site], protein: &[u8]) {
    let f = pass(layers, protein, false);
    let r = pass(layers, protein, true);
    for (i, h) in layers.iter_mut().enumerate() {
        let mut ranks: Vec<_> = h
            .choices
            .iter()
            .enumerate()
            .map(|(j, (g, c))| {
                (
                    f[i][j] + r[i][j] + i32::from(codon_aa(c) as u8 == protein[h.pos]),
                    *g,
                    *c,
                )
            })
            .collect();
        ranks.sort_unstable_by(|a, b| b.cmp(a));
        let (score, g, c) = ranks[0];
        let Some(other) = ranks.iter().find(|x| x.2 != c) else {
            continue;
        };
        h.margin = score - other.0;
        // Ties and conflicting local reference evidence are left unresolved.
        if h.margin >= 3 && codon_aa(&c) as u8 == protein[h.pos] {
            h.winner = Some(g);
        }
    }
}

pub(super) fn plan(calls: &super::paralog::Calls<'_>, protein: &str) -> Plan {
    let mut rows = Vec::new();
    let mut unsafe_pos = BTreeSet::new();
    for (&id, codons) in &calls.0 {
        let mut row = Row::new();
        for (&pos, c) in codons {
            if c.iter().all(|m| m.count_ones() == 1 && *m <= 8) {
                row.insert(pos, c.map(|m| b"ACGT"[m.trailing_zeros() as usize]));
            } else {
                unsafe_pos.insert(pos);
            }
        }
        if row.len() >= 10 {
            rows.push((id, row));
        } else {
            unsafe_pos.extend(row.keys().copied());
        }
    }
    // Longest first, stable ID tiebreak. Only merge if the entire overlapping
    // footprint agrees and there is a unique compatible recipient.
    rows.sort_by_key(|(id, r)| (std::cmp::Reverse(r.len()), *id));
    let mut plan = Plan::default();
    let mut groups: Vec<Row> = Vec::new();
    for (id, row) in rows {
        let mut compatible = groups.iter().enumerate().filter_map(|(i, r)| {
            if row.last_key_value()?.0 < r.first_key_value()?.0
                || r.last_key_value()?.0 < row.first_key_value()?.0
            {
                return None;
            }
            let (n, d, _) = overlap(&row, r);
            (n >= 10 && d == 0).then_some(i)
        });
        if let (Some(i), None) = (compatible.next(), compatible.next()) {
            groups[i].extend(row);
            plan.groups[i].push(id.to_owned());
        } else {
            groups.push(row);
            plan.groups.push(vec![id.to_owned()]);
        }
    }
    let mut columns = BTreeMap::<usize, Vec<(usize, Codon)>>::new();
    for (i, row) in groups.iter().enumerate() {
        for (&q, &c) in row {
            columns.entry(q).or_default().push((i, c));
        }
    }
    let mut pairs = BTreeMap::new();
    let mut first = 0;
    for (pos, choices) in columns {
        if choices.iter().all(|x| x.1 == choices[0].1) {
            continue;
        }
        let mut strong = !unsafe_pos.contains(&pos)
            && protein.as_bytes()[pos].is_ascii_uppercase()
            && !b"XBZJUO".contains(&protein.as_bytes()[pos]);
        for (j, &(g, c)) in choices.iter().enumerate() {
            for &(k, d) in &choices[..j] {
                if c != d {
                    strong &= *pairs.entry((k, g)).or_insert_with(|| {
                        let (n, nt, aa) = overlap(&groups[g], &groups[k]);
                        n >= 10 && aa >= 3 && aa * 10 >= n && nt >= 4
                    });
                }
            }
        }
        if !strong {
            decide(&mut plan.sites[first..], protein.as_bytes());
            first = plan.sites.len();
            continue;
        }
        plan.sites.push(Site {
            pos,
            choices,
            winner: None,
            margin: 0,
            added: 0,
            support: [0; 2],
            proposed: None,
            nearby_rival: false,
            context_veto: false,
            footprint: None,
        });
    }
    decide(&mut plan.sites[first..], protein.as_bytes());
    plan.signatures(&groups);
    plan
}

// Commit after read rescue so a chosen path cannot itself recruit evidence.
pub fn resolve(sco: &mut super::exon_recovery::ScoSequence) {
    if sco.copy_path.sites.is_empty() {
        return;
    }
    let mut conflicts = vec![false; sco.sequence.len()];
    for mask in &sco.mask_intervals {
        if mask.reason == "base_conflict" {
            conflicts[mask.start..mask.end].fill(true);
        }
    }
    // A footprint can miss its rival at one polymorphism even though
    // the same two groups compete one codon away (e.g. an exon boundary).
    let mut contested = BTreeSet::new();
    for (h, votes) in sco
        .copy_path
        .sites
        .iter()
        .zip(&sco.copy_path.evidence.votes)
    {
        if !votes[1].starts.is_empty() {
            if let Some(w) = h.proposed {
                contested.insert((w, h.pos));
            }
        }
    }
    let original = sco.sequence.as_bytes();
    let mut dna = original.to_vec();
    for (h, votes) in sco
        .copy_path
        .sites
        .iter_mut()
        .zip(&sco.copy_path.evidence.votes)
    {
        h.support = [votes[0].starts.len(), votes[1].starts.len()];
        h.nearby_rival = h.proposed.is_some_and(|g| {
            (h.pos.saturating_sub(5)..=h.pos + 5).any(|q| q != h.pos && contested.contains(&(g, q)))
        });
        if h.support[0] < 3 || h.support[1] > 0 || h.nearby_rival {
            h.winner = None;
        }
        let Some(g) = h.winner else { continue };
        let c = h.choices.iter().find(|x| x.0 == g).unwrap().1;
        let start = h.pos * 3;
        let dst = &mut dna[start..start + 3];
        if dst
            .iter()
            .enumerate()
            .any(|(i, &b)| b != c[i] && !(b == b'N' && conflicts[start + i]))
        {
            h.winner = None;
            continue;
        }
        h.added = dst.iter().filter(|&&b| b == b'N').count();
        sco.conflict_nt -= h.added;
        dst.copy_from_slice(&c);
    }
    // Require the observed candidate word in the emitted sequence. Removing
    // one incompatible codon may break the footprint of another, so recheck
    // until every surviving footprint is complete. No new evidence is added.
    loop {
        let mut removed = false;
        for h in &mut sco.copy_path.sites {
            if h.added == 0 {
                continue;
            }
            if h.footprint.is_none_or(|(i, word)| dna[i..i + 18] != word) {
                let i = h.pos * 3;
                dna[i..i + 3].copy_from_slice(&original[i..i + 3]);
                sco.conflict_nt += h.added;
                h.added = 0;
                h.winner = None;
                h.context_veto = true;
                removed = true;
            }
        }
        if !removed {
            break;
        }
    }
    super::read_rescue::update_masks(sco, dna);
}

// A vote covers the contested codon plus five adjacent codons from a
// single group. A group is not selected if its competitor also has support.
// Symbols are stored in forward orientation, regardless of mate strand.
#[derive(Default, Debug)]
pub(super) struct Vote {
    starts: Vec<isize>,
    last: usize,
}

#[derive(Default, Debug)]
struct Evidence {
    words: std::collections::HashMap<u64, Vec<(usize, bool, bool)>>,
    votes: Vec<[Vote; 2]>,
}

fn code(s: &[u8]) -> u64 {
    s.iter().fold(0, |x, b| (x << 2) | ((b >> 1 & 3) as u64))
}

impl Plan {
    pub(super) fn record(&mut self, votes: Vec<[Vote; 2]>) {
        self.evidence.votes = votes;
    }
    fn signatures(&mut self, groups: &[Row]) {
        self.evidence
            .votes
            .resize_with(self.sites.len(), Default::default);
        for (i, h) in self.sites.iter_mut().enumerate() {
            h.proposed = h.winner;
            let Some(w) = h.winner else { continue };
            let chosen = h.choices.iter().find(|x| x.0 == w).unwrap().1;
            // Use the same footprint for all competing groups. A truncated
            // alternative must never be counted as negative read evidence.
            let Some(start) = [2, 3, 1, 4, 0, 5]
                .into_iter()
                .filter_map(|a| h.pos.checked_sub(a))
                .find(|&p| {
                    h.choices
                        .iter()
                        .all(|(g, _)| (p..p + 6).all(|q| groups[*g].contains_key(&q)))
                })
            else {
                h.winner = None;
                continue;
            };
            for &(g, c) in &h.choices {
                if c == chosen && g != w {
                    continue;
                }
                let mut word = [0; 18];
                for k in 0..6 {
                    word[k * 3..k * 3 + 3].copy_from_slice(&groups[g][&(start + k)])
                }
                if g == w {
                    h.footprint = Some((3 * start, word));
                }
                let rev = super::reverse_complement(std::str::from_utf8(&word).unwrap());
                for (s, r) in [(word.as_slice(), false), (rev.as_bytes(), true)] {
                    self.evidence
                        .words
                        .entry(code(s))
                        .or_default()
                        .push((i, c != chosen, r));
                }
            }
        }
    }
    pub(super) fn observe(&self, votes: &mut [[Vote; 2]], read: &[u8], pair: usize) {
        if self.evidence.words.is_empty() {
            return;
        }
        let (mut n, mut key) = (0, 0u64);
        for (j, &b) in read.iter().enumerate() {
            if !b"ACGT".contains(&b) {
                n = 0;
                key = 0;
                continue;
            }
            key = ((key << 2) | ((b >> 1 & 3) as u64)) & ((1u64 << 36) - 1);
            n += 1;
            if n < 18 {
                continue;
            }
            if let Some(hits) = self.evidence.words.get(&key) {
                for &(i, other, reverse) in hits {
                    let v = &mut votes[i][usize::from(other)];
                    let offset = if reverse {
                        read.len() - 1 - j
                    } else {
                        j + 1 - 18
                    } as isize;
                    if v.last != pair && v.starts.len() < 32 && !v.starts.contains(&offset) {
                        v.last = pair;
                        v.starts.push(offset);
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gene_annotation::paralog::Calls;

    #[test]
    fn collapse_compatible_rows_but_keep_alternative_and_tied_states() {
        let mut calls = Calls::default();
        for q in 0..20 {
            calls.add("sample", q, [4, 2, 8]);
            if q < 14 {
                calls.add("contained", q, [4, 2, 8]);
            }
            calls.add("rival", q, if q < 6 { [1, 1, 1] } else { [4, 2, 8] });
        }
        let p = plan(&calls, &"A".repeat(20));
        assert_eq!(p.groups.len(), 2);
        assert_eq!(p.sites.len(), 6);
        assert!(p.sites.iter().all(|h| h.winner.is_some() && h.margin >= 3));
        let p = plan(&calls, "KKKAAAAAAAAAAAAAAAAA");
        assert!(p.sites.iter().all(|h| h.winner.is_none()));
    }

    #[test]
    fn path_does_not_follow_alternating_local_winners() {
        let mut sites = (0..12)
            .map(|pos| Site {
                pos,
                choices: vec![(0, *b"GCT"), (1, *b"AAA")],
                winner: None,
                margin: 0,
                added: 0,
                support: [0; 2],
                proposed: None,
                nearby_rival: false,
                context_veto: false,
                footprint: None,
            })
            .collect::<Vec<_>>();
        decide(&mut sites, b"AKAKAKAKAKAK");
        assert!(sites.iter().all(|h| h.winner.is_none()));
        decide(&mut sites, b"AAAAAKAAAAAA");
        assert!(sites.iter().all(|h| h.winner != Some(1)));
        assert!(sites[5].winner.is_none());
        assert_eq!(sites[7].winner, Some(0));
    }
    #[test]
    fn starts_are_independent_of_depth_and_mate_duplication() {
        let mut p = Plan::default();
        let s = b"AAGCTCGTACTGCATGAG";
        p.evidence.words.insert(code(s), vec![(0, false, false)]);
        let mut votes = [[Vote::default(), Vote::default()]];
        p.observe(&mut votes, s, 1);
        p.observe(&mut votes, s, 2);
        p.observe(&mut votes, b"NAAGCTCGTACTGCATGAG", 1);
        assert_eq!(votes[0][0].starts.len(), 1);
        p.observe(&mut votes, b"NAAGCTCGTACTGCATGAG", 3);
        assert_eq!(votes[0][0].starts.len(), 2);
    }
    #[test]
    fn a_real_candidate_word_must_survive_in_the_final_composite() {
        use crate::gene_annotation::exon_recovery::{reconstruct_with_candidates, MaskInterval};
        let aa = "A".repeat(20);
        let mut calls = Calls::default();
        for i in 0..20 {
            calls.add("target", i, [4, 2, 8]);
            calls.add(
                "other",
                i,
                if (5..10).contains(&i) {
                    [1, 1, 1]
                } else {
                    [4, 2, 8]
                },
            );
        }
        for bad_flank in [false, true] {
            let mut seq = reconstruct_with_candidates(
                &[],
                &BTreeMap::from([("p".into(), aa.clone())]),
                None,
                &BTreeMap::new(),
            )
            .unwrap();
            seq.sequence = "GCT".repeat(20);
            if bad_flank {
                seq.sequence.replace_range(30..33, "GCC");
            }
            seq.sequence.replace_range(15..30, &"N".repeat(15));
            seq.mask_intervals = vec![MaskInterval {
                start: 15,
                end: 30,
                reason: "base_conflict",
            }];
            seq.conflict_nt = 15;
            seq.missing_nt = 0;
            seq.copy_path = plan(&calls, &aa);
            for v in &mut seq.copy_path.evidence.votes {
                v[0].starts = vec![1, 2, 3];
            }
            resolve(&mut seq);
            if bad_flank {
                assert_eq!(&seq.sequence[30..33], "GCC");
                assert_eq!(seq.conflict_nt, 15);
                assert!(seq
                    .copy_path
                    .sites
                    .iter()
                    .all(|h| h.context_veto && h.winner.is_none()));
            } else {
                assert_eq!(seq.sequence, "GCT".repeat(20));
                assert!(seq.mask_intervals.is_empty());
            }
        }
    }
}
