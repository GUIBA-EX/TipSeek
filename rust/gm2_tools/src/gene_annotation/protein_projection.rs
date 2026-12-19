//! Conservative residue coordinates between orthologous reference proteins.
//! A position is usable only if all minimum-cost alignments agree. Insertions,
//! repeat-shift alternatives and weak local anchors are left unmapped.
const INF: u32 = u32::MAX / 4;
const MAX_CELLS: usize = 4_000_000;

// The first pass uses exactly the historical band. Its cost is both the
// certificate for the second pass and part of the resource-limit policy.
fn fits(n: usize, m: usize, width: usize) -> bool {
    let mut cells = 0;
    for i in 0..=n {
        cells += (i + width).min(m) + 1 - i.saturating_sub(width);
        if cells > MAX_CELLS {
            return false;
        }
    }
    true
}

trait Score: Copy {
    fn store(cost: u32) -> Self;
    fn load(self) -> u32;
}
impl Score for u32 {
    fn store(cost: u32) -> Self {
        cost
    }
    fn load(self) -> u32 {
        self
    }
}
impl Score for u16 {
    fn store(cost: u32) -> Self {
        cost as u16
    }
    fn load(self) -> u32 {
        u32::from(self)
    }
}

struct Workspace<T> {
    forward: Vec<T>,
    offsets: Vec<usize>,
    row: Vec<u32>,
}
impl<T: Score> Workspace<T> {
    const fn new() -> Self {
        Self {
            forward: Vec::new(),
            offsets: Vec::new(),
            row: Vec::new(),
        }
    }

    // row[j+1] holds the previous row until we visit j. Only the certified
    // pass needs a matrix for checking all optimal edges on the return scan.
    fn forward(&mut self, a: &[u8], b: &[u8], left: usize, right: usize, save: bool) -> u32 {
        self.forward.clear();
        self.offsets.clear();
        self.row.resize(b.len() + 2, INF);
        self.row.fill(INF);
        self.row[1] = 0;
        for i in 0..=a.len() {
            let lo = i.saturating_sub(left);
            let hi = b.len().min(i + right);
            if save {
                self.offsets.push(self.forward.len());
            }
            let mut diagonal = self.row[lo];
            let mut horizontal = INF;
            for j in lo..=hi {
                let above = self.row[j + 1];
                let sub = if i == 0 {
                    if j == 0 {
                        0
                    } else {
                        INF
                    }
                } else if j == 0 {
                    INF
                } else {
                    diagonal + u32::from(a[i - 1] != b[j - 1])
                };
                let v = sub.min(above.min(horizontal) + 2);
                if save {
                    self.forward.push(T::store(v));
                }
                diagonal = above;
                horizontal = v;
                self.row[j + 1] = v;
            }
        }
        self.row[b.len() + 1]
    }

    fn solve(&mut self, a: &[u8], b: &[u8], width: usize) -> Option<(Vec<Option<usize>>, u32)> {
        let (n, m) = (a.len(), b.len());
        let upper = self.forward(a, b, width, width, false);
        let gaps = (upper / 2) as usize;
        if gaps > width && !fits(n, m, gaps) {
            return None;
        }
        // Every optimal path has at most 'gaps' insertions plus deletions,
        // and insertions minus deletions is m-n. Bound each side separately.
        let left = (gaps + n - m) / 2;
        let right = (gaps + m - n) / 2;
        let cost = self.forward(a, b, left, right, true);
        let mut positions = vec![None; n];
        self.row.fill(INF);
        for i in (0..=n).rev() {
            let lo = i.saturating_sub(left);
            let hi = m.min(i + right);
            let mut diagonal = self.row[hi + 1];
            let mut horizontal = INF;
            let mut unique = None;
            let mut ambiguous = false;
            let start = self.offsets[i];
            let prefixes = &self.forward[start..start + hi - lo + 1];
            for j in (lo..=hi).rev() {
                let below = self.row[j];
                let sub = if i == n {
                    if j == m {
                        0
                    } else {
                        INF
                    }
                } else if j == m {
                    INF
                } else {
                    diagonal + u32::from(a[i] != b[j])
                };
                let prefix = prefixes[j - lo].load();
                if i < n {
                    if prefix + 2 + below == cost {
                        ambiguous = true;
                    }
                    if prefix + sub == cost {
                        ambiguous |= unique.is_some();
                        unique = Some(j);
                    }
                }
                let v = sub.min(below.min(horizontal) + 2);
                diagonal = below;
                horizontal = v;
                self.row[j] = v;
            }
            if i < n && !ambiguous {
                positions[i] = unique;
            }
        }
        Some((positions, cost))
    }
}

pub(super) fn solve(a: &[u8], b: &[u8]) -> Option<(Vec<Option<usize>>, u32)> {
    use std::cell::RefCell;
    thread_local! {
        static SMALL: RefCell<Workspace<u16>> = const { RefCell::new(Workspace::new()) };
        static LARGE: RefCell<Workspace<u32>> = const { RefCell::new(Workspace::new()) };
    }
    let width = a.len().abs_diff(b.len()) + 16;
    if !fits(a.len(), b.len(), width) {
        return None;
    }
    // Any reachable prefix can follow the diagonal then use terminal gaps.
    if a.len().max(b.len()) <= usize::from(u16::MAX) / 2 {
        SMALL.with(|w| w.borrow_mut().solve(a, b, width))
    } else {
        LARGE.with(|w| w.borrow_mut().solve(a, b, width))
    }
}

#[cfg(test)]
struct Band {
    start: Vec<usize>,
    end: Vec<usize>,
    offset: Vec<usize>,
    values: Vec<u32>,
}
#[cfg(test)]
impl Band {
    fn new(n: usize, m: usize, width: usize) -> Option<Self> {
        let mut start = Vec::new();
        let mut end = Vec::new();
        let mut offset = Vec::new();
        let mut cells = 0;
        for i in 0..=n {
            let a = i.saturating_sub(width).min(m + 1);
            let b = (i + width + 1).min(m + 1);
            start.push(a);
            end.push(b);
            offset.push(cells);
            cells += b.saturating_sub(a);
            if cells > MAX_CELLS {
                return None;
            }
        }
        Some(Self {
            start,
            end,
            offset,
            values: vec![INF; cells],
        })
    }
    fn get(&self, i: usize, j: usize) -> u32 {
        if i >= self.start.len() || j < self.start[i] || j >= self.end[i] {
            INF
        } else {
            self.values[self.offset[i] + j - self.start[i]]
        }
    }
    fn set(&mut self, i: usize, j: usize, value: u32) {
        self.values[self.offset[i] + j - self.start[i]] = value;
    }
}

#[cfg(test)]
fn align(a: &[u8], b: &[u8], width: usize) -> Option<(Band, Band, u32)> {
    let (n, m) = (a.len(), b.len());
    let mut forward = Band::new(n, m, width)?;
    for i in 0..=n {
        for j in forward.start[i]..forward.end[i] {
            let mut cost = if i == 0 && j == 0 { 0 } else { INF };
            if i > 0 {
                cost = cost.min(forward.get(i - 1, j) + 2);
            }
            if j > 0 {
                cost = cost.min(forward.get(i, j - 1) + 2);
            }
            if i > 0 && j > 0 {
                cost = cost.min(forward.get(i - 1, j - 1) + u32::from(a[i - 1] != b[j - 1]));
            }
            forward.set(i, j, cost);
        }
    }
    let cost = forward.get(n, m);
    if cost >= INF {
        return None;
    }
    let mut backward = Band::new(n, m, width)?;
    for i in (0..=n).rev() {
        for j in (backward.start[i]..backward.end[i]).rev() {
            let mut value = if i == n && j == m { 0 } else { INF };
            if i < n {
                value = value.min(backward.get(i + 1, j) + 2);
            }
            if j < m {
                value = value.min(backward.get(i, j + 1) + 2);
            }
            if i < n && j < m {
                value = value.min(backward.get(i + 1, j + 1) + u32::from(a[i] != b[j]));
            }
            backward.set(i, j, value);
        }
    }
    Some((forward, backward, cost))
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ResidueMap {
    pub positions: Vec<Option<usize>>,
    pub status: &'static str,
    pub cost: Option<u32>,
}

pub fn map(source: &str, backbone: &str) -> ResidueMap {
    map_with_bridges(source, backbone, &mut Vec::new())
}

/// A bridge can only restore a filtered diagonal of the globally certified
/// alignment. The two flanks must also be observed in the same sample model.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct Bridge {
    pub start: usize,
    pub target: usize,
    pub end: usize,
    pub residues: Vec<u8>,
}
pub(super) const FLANK: usize = 3;
pub(super) fn map_with_bridges(
    source: &str,
    backbone: &str,
    bridges: &mut Vec<Bridge>,
) -> ResidueMap {
    let result = if source == backbone || source.is_empty() || backbone.is_empty() {
        None
    } else {
        solve(source.as_bytes(), backbone.as_bytes())
    };
    from_coordinates(source, backbone, bridges, &mut Vec::new(), result)
}

pub(super) fn from_coordinates(
    source: &str,
    backbone: &str,
    bridges: &mut Vec<Bridge>,
    columns: &mut Vec<Option<usize>>,
    coordinates: Option<(Vec<Option<usize>>, u32)>,
) -> ResidueMap {
    let (a, b) = (source.as_bytes(), backbone.as_bytes());
    let rejected = |status| ResidueMap {
        positions: vec![None; a.len()],
        status,
        cost: None,
    };
    if a == b {
        columns.extend((0..a.len()).map(Some));
        return ResidueMap {
            positions: (0..a.len()).map(Some).collect(),
            status: "identical_reference",
            cost: Some(0),
        };
    }
    if a.is_empty() || b.is_empty() {
        return rejected("empty_reference");
    }
    let Some((mut positions, cost)) = coordinates else {
        return rejected("alignment_resource_limit");
    };
    let paired = positions.iter().flatten().count();
    let identical = positions
        .iter()
        .enumerate()
        .filter(|(i, j)| j.is_some_and(|j| a[*i] == b[j] && !b"X*".contains(&a[*i])))
        .count();
    if paired == 0 || identical * 5 < paired * 3 {
        return rejected("weak_reference_homology");
    }
    let original = positions.clone();
    for (i, slot) in positions.iter_mut().enumerate() {
        if slot.is_none() {
            continue;
        }
        let start = i.saturating_sub(3);
        let end = (i + 4).min(a.len());
        let matches = (start..end)
            .filter(|&k| original[k].is_some_and(|j| a[k] == b[j] && !b"X*".contains(&a[k])))
            .count();
        if b"X*".contains(&a[i]) || matches * 10 < (end - start) * 7 {
            *slot = None;
        }
    }
    // Do not change the primary map, model dominance, or reference choice.
    // Never bridge ties, indels, resource-limit failures, or unknown residues.
    let mut i = 0;
    while i < a.len() {
        if positions[i].is_some() {
            i += 1;
            continue;
        }
        let start = i;
        while i < a.len() && positions[i].is_none() {
            i += 1;
        }
        if i - start > 9 || start < FLANK || i + FLANK > a.len() {
            continue;
        }
        let first = start - FLANK;
        let last = i + FLANK;
        let Some(origin) = original[first] else {
            continue;
        };
        if !(first..last).all(|k| {
            let t = origin + k - first;
            original[k] == Some(t)
                && b"ACDEFGHIKLMNPQRSTVWY".contains(&a[k])
                && b"ACDEFGHIKLMNPQRSTVWY".contains(&b[t])
                && ((start..i).contains(&k) || (positions[k] == Some(t) && a[k] == b[t]))
        }) {
            continue;
        }
        let diverse = (first..start)
            .chain(i..last)
            .fold(0u32, |seen, k| seen | (1 << (a[k] - b'A')));
        if diverse.count_ones() < 4 {
            continue;
        }
        bridges.push(Bridge {
            start,
            target: origin + FLANK,
            end: i,
            residues: a[start..i].to_vec(),
        });
    }
    *columns = original;
    ResidueMap {
        positions,
        status: "unambiguous_anchored_alignment",
        cost: Some(cost),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn cost_certified_band_agrees_with_full_matrix_on_large_internal_indels() {
        let source = "ACDEFGHIKLMNPQRSTVWY".repeat(10);
        let target = format!(
            "{}{}{}{}",
            &source[..30],
            &source[70..150],
            "W".repeat(40),
            &source[150..]
        );
        let a = source.as_bytes();
        let b = target.as_bytes();
        let (_, _, upper) = align(a, b, 16).unwrap();
        let width = 16.max((upper / 2) as usize);
        let (f, r, cost) = align(a, b, width).unwrap();
        let (full_f, full_r, full_cost) = align(a, b, a.len().max(b.len())).unwrap();
        assert_eq!(cost, full_cost);
        for (i, base) in a.iter().enumerate() {
            let edges = |forward: &Band, backward: &Band| {
                let mut alternatives = Vec::new();
                for j in 0..=b.len() {
                    if forward.get(i, j) + 2 + backward.get(i + 1, j) == cost {
                        alternatives.push(None);
                    }
                    if j < b.len()
                        && forward.get(i, j) + u32::from(*base != b[j]) + backward.get(i + 1, j + 1)
                            == cost
                    {
                        alternatives.push(Some(j));
                    }
                }
                alternatives
            };
            assert_eq!(edges(&f, &r), edges(&full_f, &full_r));
        }
    }
    #[test]
    fn insertion_preserves_downstream_coordinates_and_is_not_copied() {
        let result = map("MKWVTFGQISLLFLFSSAYSR", "MKWVTFISLLFLFSSAYSR");
        assert_eq!(result.positions[6], None);
        assert_eq!(result.positions[7], None);
        assert_eq!(*result.positions.last().unwrap(), Some(18));
    }
    #[test]
    fn repeat_shift_alternatives_are_unmapped() {
        let result = map("MKWVAAAAAGTFISP", "MKWVAAAAGTFISP");
        assert!(result.positions[4..9].iter().all(Option::is_none));
        assert_eq!(*result.positions.last().unwrap(), Some(13));
    }
    #[test]
    fn substitutions_can_map_when_flanks_agree_but_unrelated_sequences_cannot() {
        let a = "MKWVTFISLLFLFSSAYSR";
        let b = "MKWVTFISLAFLFSSAYSR";
        assert_eq!(map(a, b).positions[9], Some(9));
        assert!(map("AAAAAAAAAAA", "WWWWWWWWWWW")
            .positions
            .iter()
            .all(Option::is_none));
        assert_eq!(
            map(a, a).positions,
            (0..a.len()).map(Some).collect::<Vec<_>>()
        );
    }
    #[test]
    fn bridges_never_resolve_ambiguous_shifts_or_insertions() {
        for (a, b) in [
            ("MKWVAAAAAGTFISP", "MKWVAAAAGTFISP"),
            ("MKWVTFGQISLLFLFSSAYSR", "MKWVTFISLLFLFSSAYSR"),
            ("MKWVTFXXXLLFLFSSAYSR", "MKWVTFISALLFLFSSAYSR"),
        ] {
            let mut spans = Vec::new();
            map_with_bridges(a, b, &mut spans);
            assert!(spans.is_empty());
        }
    }
}

#[cfg(test)]
mod regression {
    use super::*;
    fn check(a: &[u8], b: &[u8]) {
        let (f, r, cost) = align(a, b, a.len().max(b.len())).unwrap();
        let mut pos = vec![None; a.len()];
        for (i, cell) in pos.iter_mut().enumerate() {
            let mut tied = false;
            for j in 0..=b.len() {
                let p = f.get(i, j);
                tied |= p + 2 + r.get(i + 1, j) == cost;
                if j < b.len() && p + u32::from(a[i] != b[j]) + r.get(i + 1, j + 1) == cost {
                    tied |= cell.is_some();
                    *cell = Some(j);
                }
            }
            if tied {
                *cell = None;
            }
        }
        let result = solve(a, b).unwrap();
        assert_eq!(result, (pos, cost), "{a:?} vs {b:?}");
        assert_eq!(
            Workspace::<u32>::new().solve(a, b, a.len().abs_diff(b.len()) + 16),
            Some(result)
        );
    }
    #[test]
    fn rolling_rows_match_every_optimal_edge() {
        let mut x = 25u32;
        let mut sequence = |len| {
            (0..len)
                .map(|_| {
                    x = x.wrapping_mul(1664525).wrapping_add(1013904223);
                    b"AAACGTX*"[(x >> 29) as usize]
                })
                .collect::<Vec<_>>()
        };
        for i in 1..=160 {
            check(&sequence(i), &sequence(1 + i * 71 % 135));
        }
        let a = "ACDEFGHIKLMNPQRSTVWY".repeat(12);
        let b = format!("{}{}{}{}", &a[..23], &a[82..190], "X".repeat(63), &a[190..]);
        check(a.as_bytes(), b.as_bytes());
        check(b.as_bytes(), a.as_bytes());
    }
    #[test]
    fn legacy_cell_budget_and_wide_integer_fallback() {
        assert!(solve(&[b'A'; 3000], &[b'C'; 3000]).is_none());
        assert!(solve(&[b'A'; 100], &[b'C'; 45000]).is_none());
        let a = vec![b'A'; 33000];
        let mut b = a.clone();
        b[123] = b'C';
        let (positions, cost) = solve(&a, &b).unwrap();
        assert_eq!(cost, 1);
        assert!(positions.iter().enumerate().all(|(i, j)| *j == Some(i)));
    }
}
