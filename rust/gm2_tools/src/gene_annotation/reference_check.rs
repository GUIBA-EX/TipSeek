//! Independent protein votes on the frozen reference coordinates.
use super::secondary::{group, Profile};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Debug, Default)]
pub struct Guide {
    /// X marks an insufficiently supported column. Never copied to sample DNA.
    pub consensus: String,
    pub sources: usize,
    pub changed: usize,
    pub counts: Vec<(usize, usize)>,
}

impl Guide {
    pub(super) fn build(
        proteins: &BTreeMap<String, String>,
        reference: &str,
        profile: &Profile,
    ) -> Self {
        let backbone = proteins[reference].as_bytes();
        let mut tally = vec![[0usize; 26]; backbone.len()];
        let mut groups = BTreeMap::<&str, Vec<&str>>::new();
        for id in profile.rows.keys() {
            let source = group(id);
            if source != group(reference) {
                groups.entry(source).or_default().push(id);
            }
        }
        let mut sources = 0;
        let mut seen = BTreeSet::new();
        for ids in groups.values() {
            // Ambiguous rows and gaps abstain. Different translations of
            // one source can never cast multiple votes at the same column.
            let mut row = vec![0u8; backbone.len()];
            for &id in ids {
                for (target, b) in profile.rows[id].iter().zip(proteins[id].bytes()) {
                    let Some(t) = *target else { continue };
                    if !b"ACDEFGHIKLMNPQRSTVWY".contains(&b) {
                        continue;
                    }
                    let slot = &mut row[t];
                    if *slot == 0 {
                        *slot = b;
                    } else if *slot != b {
                        *slot = b'?';
                    }
                }
            }
            if !row.iter().any(u8::is_ascii_uppercase) || !seen.insert(row.clone()) {
                continue;
            }
            sources += 1;
            for (counts, b) in tally.iter_mut().zip(row) {
                if b.is_ascii_uppercase() {
                    counts[(b - b'A') as usize] += 1;
                }
            }
        }
        let mut result = Self {
            sources,
            ..Default::default()
        };
        for (&aa, votes) in backbone.iter().zip(tally) {
            let total = votes.iter().sum::<usize>();
            let (i, &n) = votes.iter().enumerate().max_by_key(|(_, n)| **n).unwrap();
            let residue = if n >= 2 && 3 * n >= 2 * total {
                b'A' + i as u8
            } else {
                b'X'
            };
            result.changed += usize::from(residue != b'X' && residue != aa);
            result.consensus.push(residue as char);
            result.counts.push((n, total));
        }
        result
    }
    pub fn template(&self, backbone: &str) -> String {
        self.consensus
            .bytes()
            .zip(backbone.bytes())
            .map(|(a, b)| if a == b'X' { b as char } else { a as char })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn collapse_rows_exclude_backbone_and_abstain_on_ties() {
        let mut profile = Profile::default();
        let mut refs = BTreeMap::new();
        for (id, seq) in [
            ("p", "AAAA"),
            ("p__auto1", "AMAA"),
            ("a", "CMAC"),
            ("same", "CMAC"),
            ("b__auto1", "CKTD"),
            ("b__auto2", "CKTE"),
            ("c", "AMTX"),
        ] {
            refs.insert(id.to_owned(), seq.to_owned());
            profile
                .rows
                .insert(id.to_owned(), (0..4).map(Some).collect());
        }
        let guide = Guide::build(&refs, "p", &profile);
        assert_eq!(guide.sources, 3);
        assert_eq!(guide.counts, [(2, 3), (2, 3), (2, 3), (1, 1)]);
        assert_eq!(guide.consensus, "CMTX");
        assert_eq!(guide.template("AAAA"), "CMTA");
        assert_eq!(guide.changed, 3);
        profile.rows.remove("c");
        assert_eq!(Guide::build(&refs, "p", &profile).consensus, "CXXX");
    }
}
