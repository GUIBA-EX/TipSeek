//! Keep ID spelling and alignment order, including legacy names and TSKPAD.
//! The row number is the local ID. Offsets share a single string per family.
use super::*;
type Key = (String, String);
#[derive(Default)]
pub(super) struct Ids {
    names: String,
    // End of internal name, end of candidate name, sequence length.
    rows: Vec<(usize, usize, usize)>,
    excluded: Vec<bool>,
}
impl Ids {
    fn push(&mut self, internal: &str, candidate: &str, length: usize) {
        self.names.push_str(internal);
        let split = self.names.len();
        self.names.push_str(candidate);
        self.rows.push((split, self.names.len(), length));
        self.excluded.push(false);
    }

    pub(super) fn iter(&self) -> impl Iterator<Item = (&str, &str, usize, bool)> {
        let mut start = 0;
        self.rows
            .iter()
            .zip(&self.excluded)
            .map(move |(&(split, end, len), &skip)| {
                let item = (
                    &self.names[start..split],
                    &self.names[split..end],
                    len,
                    skip,
                );
                start = end;
                item
            })
    }
    fn name(&self, index: usize) -> &str {
        let (split, end, _) = self.rows[index];
        &self.names[split..end]
    }
}

#[derive(Default)]
struct Group {
    ids: Ids,
    // Lazily indexed on the first exclusion. A sorted permutation also handles
    // repeated names and noncontiguous legacy groups without reordering rows.
    by_name: Vec<usize>,
}
impl Group {
    fn exclude(&mut self, name: &str) {
        if self.by_name.is_empty() {
            self.by_name.extend(0..self.ids.rows.len());
            self.by_name
                .sort_unstable_by(|&a, &b| self.ids.name(a).cmp(self.ids.name(b)));
        }
        let first = self.by_name.partition_point(|&i| self.ids.name(i) < name);
        for &i in &self.by_name[first..] {
            if self.ids.name(i) != name {
                break;
            }
            self.ids.excluded[i] = true;
        }
    }
}

// Reuse the CSV reader's allocation. Do not assume that the two manifests
// have matching row counts or even matching sample/family order.
pub(super) fn load(annotation: &Path) -> io::Result<BTreeMap<Key, Ids>> {
    let dir = annotation.join("manifest");
    let mut groups = BTreeMap::<Key, Group>::new();
    let mut row = csv::StringRecord::new();
    let mut key = Key::default();
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_path(dir.join("id_map.tsv"))?;
    let mut current = None;
    while reader.read_record(&mut row)? {
        if row.len() < 5 {
            return Err(invalid("truncated cached ID map"));
        }
        if current.is_none() || row[0] != key.0 || row[1] != key.1 {
            key = (row[0].to_owned(), row[1].to_owned());
            current = Some(groups.entry(key.clone()).or_default());
        }
        current.as_mut().unwrap().ids.push(
            &row[2],
            &row[3],
            row[4]
                .parse()
                .map_err(|_| invalid("invalid cached candidate length"))?,
        );
    }
    let states = dir.join("candidate_manifest.tsv");
    if states.is_file() {
        let mut reader = csv::ReaderBuilder::new()
            .delimiter(b'\t')
            .from_path(states)?;
        let state = reader
            .headers()?
            .iter()
            .position(|x| x == "state")
            .ok_or_else(|| invalid("cached manifest lacks state"))?;
        let mut current = None;
        while reader.read_record(&mut row)? {
            if row.len() < 3 {
                return Err(invalid("truncated cached manifest"));
            }
            if !matches!(
                &row[state],
                "protein_screen_rejected"
                    | "miniprot_failed"
                    | "exonerate_failed"
                    | "exonerate_rs_failed"
            ) {
                continue;
            }
            if current.is_none() || row[0] != key.0 || row[1] != key.1 {
                key = (row[0].to_owned(), row[1].to_owned());
                current = groups.get_mut(&key);
            }
            if let Some(group) = current.as_mut() {
                group.exclude(&row[2]);
            }
        }
    }
    Ok(groups.into_iter().map(|(k, g)| (k, g.ids)).collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn unordered_legacy_and_duplicate_ids() {
        let base = std::env::temp_dir().join(format!("tipseek-replay-ids-{}", std::process::id()));
        let dir = base.join("manifest");
        fs::create_dir_all(&dir).unwrap();
        fs::write(dir.join("id_map.tsv"),"s\tf\ti\tc\tn\nA\tf\told\tid α\t3\nB\tf\tTSK000001\tid α\t6\nA\tf\tTSKPAD2\tp\t5\nA\tf\tother\tid α\t9\n").unwrap();
        let key = ("A".into(), "f".into());
        assert!(load(&base).unwrap()[&key].iter().all(|i| !i.3));
        fs::write(dir.join("candidate_manifest.tsv"),"s\tf\tc\tstate\nA\tf\tp\tminiprot_failed\nB\tf\tnone\texonerate_failed\nA\tf\tid α\tprotein_screen_rejected\nA\tf\tid α\tcomplete\n").unwrap();
        let result = load(&base).unwrap();
        assert_eq!(
            result[&key].iter().collect::<Vec<_>>(),
            [
                ("old", "id α", 3, true),
                ("TSKPAD2", "p", 5, true),
                ("other", "id α", 9, true)
            ]
        );
        assert!(!result[&("B".into(), "f".into())].excluded[0]);
        fs::remove_dir_all(base).unwrap();
    }
}
