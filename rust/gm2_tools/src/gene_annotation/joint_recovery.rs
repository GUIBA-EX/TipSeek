//! Extend a placed coding fragment with DNA from a different candidate.
//! A frozen set of overlaps prevents iterative propagation through repeats.
use super::{
    codon_aa, exon_recovery,
    local_exons::{add_bases, Fragment},
    reverse_complement, GeneModel, Interval, Strand,
};
use std::collections::{BTreeMap, HashMap};

const ANCHOR: usize = 7;
const WIDTH: usize = ANCHOR * 3;
const MIN_EXTENSION: usize = 3;

#[derive(Default)]
pub(super) struct Placements<'a> {
    // Physical start of each contiguous codon in coding orientation.
    runs: BTreeMap<(&'a str, Strand, i128), Vec<usize>>,
}

impl<'a> Placements<'a> {
    pub(super) fn record(
        &mut self,
        id: &'a str,
        strand: Strand,
        coords: [usize; 3],
        target: usize,
    ) {
        let step = if strand == Strand::Forward { 1 } else { -1 };
        if coords[1] as i128 - coords[0] as i128 != step
            || coords[2] as i128 - coords[1] as i128 != step
        {
            return;
        }
        let diagonal = coords[0] as i128 - step * 3 * target as i128;
        self.runs
            .entry((id, strand, diagonal))
            .or_default()
            .push(target);
    }
}

struct Edge<'a> {
    target: usize,
    donor: &'a str,
    alternate: Option<&'a str>,
    forward: bool,
}

fn unique_site(needle: &[u8], text: &[u8]) -> bool {
    text.windows(needle.len())
        .filter(|w| *w == needle)
        .take(2)
        .count()
        == 1
}

fn edges<'a>(
    protein: &[u8],
    bases: &[u8],
    placements: Placements<'a>,
    fragments: &'a [Fragment],
) -> HashMap<[u8; WIDTH], Option<Edge<'a>>> {
    let mut anchors: HashMap<[u8; WIDTH], Option<Edge<'a>>> = HashMap::new();
    let mut record = |id: &'a str, t: usize| {
        let left = t >= MIN_EXTENSION
            && bases[3 * (t - MIN_EXTENSION)..3 * t]
                .iter()
                .all(|&m| m == 0);
        let end = t + ANCHOR;
        let right = end + MIN_EXTENSION <= protein.len()
            && bases[end * 3..(end + MIN_EXTENSION) * 3]
                .iter()
                .all(|&m| m == 0);
        if !left && !right {
            return;
        }
        let peptide = &protein[t..end];
        if !super::local_exons::informative(peptide) || !unique_site(peptide, protein) {
            return;
        }
        let mut word = [0; WIDTH];
        for (base, m) in word.iter_mut().zip(&bases[t * 3..end * 3]) {
            *base = match m {
                1 => b'A',
                2 => b'C',
                4 => b'G',
                8 => b'T',
                _ => return,
            };
        }
        if !word
            .as_chunks::<3>()
            .0
            .iter()
            .map(|c| codon_aa(c) as u8)
            .eq(peptide.iter().copied())
        {
            return;
        }
        // Multiple donors at the same site are interchangeable. Retain a
        // second distinct donor so the first can itself be an extender.
        for (key, forward) in [
            (word, true),
            (
                reverse_complement(std::str::from_utf8(&word).unwrap())
                    .as_bytes()
                    .try_into()
                    .unwrap(),
                false,
            ),
        ] {
            let slot = anchors.entry(key).or_insert_with(|| {
                Some(Edge {
                    target: t,
                    donor: id,
                    alternate: None,
                    forward,
                })
            });
            if let Some(e) = slot {
                if e.target != t || e.forward != forward {
                    *slot = None;
                } else if id != e.donor {
                    e.alternate = Some(id);
                }
            }
        }
    };
    for ((id, _, _), mut coords) in placements.runs {
        coords.sort_unstable();
        coords.dedup();
        for w in coords.windows(ANCHOR) {
            if w[ANCHOR - 1] == w[0] + ANCHOR - 1 {
                record(id, w[0]);
            }
        }
    }
    for h in fragments {
        for t in h.target.start..(h.target.end + 1).saturating_sub(ANCHOR) {
            record(&h.candidate, t);
        }
    }
    anchors
}

pub(super) fn extend(
    protein: &str,
    models: &[GeneModel],
    candidates: &BTreeMap<String, String>,
    placements: Placements<'_>,
    bases: &mut [u8],
    fragments: &mut Vec<Fragment>,
) {
    let protein = protein.as_bytes();
    let anchors = edges(protein, bases, placements, fragments);
    if anchors.is_empty() {
        return;
    }
    let mut used: BTreeMap<&str, Vec<Interval>> = BTreeMap::new();
    for m in models.iter().filter(|m| exon_recovery::eligible(m)) {
        used.entry(&m.candidate_id)
            .or_default()
            .extend(m.exons.iter().map(|e| e.interval));
    }
    for h in fragments.iter() {
        used.entry(&h.candidate).or_default().push(h.source);
    }
    let mut proposed = Vec::new();
    for (id, dna) in candidates {
        if dna.len() < WIDTH + 3 * MIN_EXTENSION {
            continue;
        }
        let mut sites = BTreeMap::new();
        for (p, word) in dna.as_bytes().windows(WIDTH).enumerate() {
            if let Some(Some(e)) = anchors.get(word) {
                if let Some(donor) = if id != e.donor {
                    Some(e.donor)
                } else {
                    e.alternate
                } {
                    sites
                        .entry(e.target)
                        .and_modify(|v| *v = None)
                        .or_insert(Some((p, e.forward, donor)));
                }
            }
        }
        if sites.is_empty() {
            continue;
        }
        let reverse = std::cell::OnceCell::new();
        let mut hits = Vec::new();
        for (t, site) in sites {
            let Some((pos, forward, donor)) = site else {
                continue;
            };
            let (s, origin, strand) = if forward {
                (dna, pos, Strand::Forward)
            } else {
                (
                    reverse.get_or_init(|| reverse_complement(dna)),
                    dna.len() - pos - WIDTH,
                    Strand::Reverse,
                )
            };
            for right in [true, false] {
                let edge = if right { t + ANCHOR } else { t };
                let start = if right { origin + WIDTH } else { origin };
                let mut len = 0;
                loop {
                    let (q, p) = if right {
                        (edge + len, start + 3 * len)
                    } else {
                        if edge <= len || start < 3 * (len + 1) {
                            break;
                        }
                        (edge - len - 1, start - 3 * (len + 1))
                    };
                    let Some(c) = s.as_bytes().get(p..p + 3) else {
                        break;
                    };
                    if q >= protein.len()
                        || bases[q * 3..q * 3 + 3] != [0; 3]
                        || !b"ACDEFGHIKLMNPQRSTVWY".contains(&protein[q])
                        || codon_aa(c) as u8 != protein[q]
                    {
                        break;
                    }
                    len += 1;
                }
                if len < MIN_EXTENSION {
                    continue;
                }
                let a = if right { start } else { start - 3 * len };
                let q = if right { edge } else { edge - len };
                let x = if forward { a } else { dna.len() - a - 3 * len };
                let source = Interval {
                    start: x,
                    end: x + 3 * len,
                };
                if used
                    .get(id.as_str())
                    .is_some_and(|v| v.iter().any(|u| u.overlap(source) > 0))
                {
                    continue;
                }
                let target = Interval {
                    start: q,
                    end: q + len,
                };
                hits.push(Fragment {
                    candidate: id.clone(),
                    strand,
                    source,
                    target,
                    dna: s[a..a + 3 * len].to_string(),
                    method: "joint_overlap",
                    support_id: Some(donor.to_owned()),
                    left_anchor_aa: if right { ANCHOR } else { 0 },
                    right_anchor_aa: if right { 0 } else { ANCHOR },
                });
            }
        }
        for (i, h) in hits.iter().enumerate() {
            if hits.iter().enumerate().any(|(j, g)| {
                i != j
                    && g.source.overlap(h.source) > 0
                    && (h.strand != g.strand || h.target != g.target || h.source != g.source)
            }) {
                continue;
            }
            if !hits[..i].iter().any(|g| g.source == h.source) {
                proposed.push(h.clone());
            }
        }
    }
    for h in proposed {
        add_bases(
            &mut bases[h.target.start * 3..h.target.end * 3],
            h.dna.as_bytes(),
        );
        fragments.push(h);
    }
}
