//! Ordered Refilter decisions. Family IDs and pair ordinals are those of the
//! source TSR directory, whose checksum includes the checksums of every column.
use super::*;
use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{Read, Write};
use tempfile::NamedTempFile;

pub const KEEP_FILE: &str = "reads.keep";
const MAGIC: &[u8; 8] = b"TSK\0\x01\x00LE";

/// Bit zero selects R1, bit one selects R2. Linked mode stores one bit per
/// pair and expands it to both mates on access.
pub struct Mask {
    linked: bool,
    pairs: usize,
    data: Vec<u8>,
}

impl Mask {
    fn bytes(pairs: usize, linked: bool) -> usize {
        pairs.div_ceil(if linked { 8 } else { 4 })
    }

    pub fn new(linked: bool) -> Self {
        Self {
            linked,
            pairs: 0,
            data: Vec::new(),
        }
    }

    pub fn push(&mut self, mates: u8) {
        assert!(mates <= 3 && (!self.linked || matches!(mates, 0 | 3)));
        let i = self.pairs;
        self.pairs += 1;
        if self.data.len() < Self::bytes(self.pairs, self.linked) {
            self.data.push(0);
        }
        let bits = if self.linked {
            (mates & 1) << (i % 8)
        } else {
            mates << ((i % 4) * 2)
        };
        *self.data.last_mut().unwrap() |= bits;
    }

    pub fn mates(&self, i: usize) -> u8 {
        assert!(i < self.pairs);
        if self.linked {
            ((self.data[i / 8] >> (i % 8)) & 1) * 3
        } else {
            (self.data[i / 4] >> ((i % 4) * 2)) & 3
        }
    }
}

/// None means that the original Refilter would not create a FASTQ for
/// this family. A present, all-zero mask represents an empty FASTQ.
pub struct Keep {
    source: Store,
    linked: bool,
    masks: Vec<Option<Mask>>,
}

impl Keep {
    pub fn new(source: Store, linked: bool) -> Self {
        let masks = source.families().map(|_| None).collect();
        Self {
            source,
            linked,
            masks,
        }
    }

    pub fn insert(&mut self, id: usize, mask: Mask) -> io::Result<()> {
        let slot = self
            .masks
            .get_mut(id)
            .ok_or_else(|| invalid("unknown TSR family"))?;
        if slot.is_some()
            || mask.linked != self.linked
            || mask.pairs == 0
            || self.source.pairs(id) != mask.pairs as u64
        {
            return Err(invalid("invalid or duplicate TSR selection"));
        }
        *slot = Some(mask);
        Ok(())
    }

    pub fn save(&self, directory: &Path) -> io::Result<()> {
        check_directory(directory)?;
        let mut bytes = Vec::new();
        bytes.extend_from_slice(MAGIC);
        bytes.extend_from_slice(&self.source.directory_crc().to_le_bytes());
        bytes.push(self.linked as u8);
        for slot in &self.masks {
            bytes.push(slot.is_some() as u8);
            if let Some(mask) = slot {
                bytes.extend_from_slice(&mask.data);
            }
        }
        bytes.extend_from_slice(&crc32fast::hash(&bytes).to_le_bytes());
        let mut tmp = NamedTempFile::new_in(directory)?;
        tmp.write_all(&bytes)?;
        tmp.flush()?;
        tmp.persist(directory.join(KEEP_FILE))
            .map_err(|e| e.error)?;
        Ok(())
    }

    pub fn open(source: Store, path: &Path) -> io::Result<Self> {
        let mut file = File::open(path)?;
        let mut header = [0; 13];
        file.read_exact(&mut header)?;
        if &header[..8] != MAGIC || header[12] > 1 {
            return Err(invalid("unsupported reads.keep header"));
        }
        if header[8..12] != source.directory_crc().to_le_bytes() {
            return Err(invalid("reads.keep does not match the TSR directory"));
        }
        let linked = header[12] != 0;
        let mut hash = crc32fast::Hasher::new();
        hash.update(&header);
        let mut input = io::BufReader::new(file);
        let mut masks = Vec::new();
        for (_, n) in source.families() {
            let mut flag = [0];
            input.read_exact(&mut flag)?;
            hash.update(&flag);
            if flag[0] == 0 {
                masks.push(None);
                continue;
            }
            if flag[0] != 1 || n == 0 {
                return Err(invalid("invalid reads.keep family state"));
            }
            let pairs = usize::try_from(n).map_err(|_| invalid("TSR family too large"))?;
            let mut data = vec![0; Mask::bytes(pairs, linked)];
            input.read_exact(&mut data)?;
            hash.update(&data);
            let used = (pairs % 8 * if linked { 1 } else { 2 }) % 8;
            if used != 0 && data[data.len() - 1] >> used != 0 {
                return Err(invalid("nonzero reads.keep padding"));
            }
            masks.push(Some(Mask {
                linked,
                pairs,
                data,
            }));
        }
        let mut checksum = [0; 4];
        input.read_exact(&mut checksum)?;
        if hash.finalize() != u32::from_le_bytes(checksum) || input.read(&mut [0])? != 0 {
            return Err(invalid("invalid reads.keep checksum or length"));
        }
        Ok(Self {
            source,
            linked,
            masks,
        })
    }

    pub fn index(&self) -> BTreeMap<&str, usize> {
        self.source
            .families()
            .enumerate()
            .map(|(i, (name, _))| (name, i))
            .collect()
    }

    pub fn has_output(&self, id: usize) -> bool {
        self.masks.get(id).is_some_and(Option::is_some)
    }

    /// Preserve family-local ordinal and mate number, even for singletons.
    pub fn visit(
        &self,
        id: usize,
        mut consume: impl FnMut(u64, usize, &[u8], &[u8]) -> io::Result<()>,
    ) -> io::Result<()> {
        let mask = self
            .masks
            .get(id)
            .and_then(Option::as_ref)
            .ok_or_else(|| invalid("missing TSR family selection"))?;
        let mut reader = self.source.family(id)?;
        let mut pair = [(Vec::new(), Vec::new()), (Vec::new(), Vec::new())];
        loop {
            let [a, b] = &mut pair;
            if !reader.read_into([(&mut a.0, &mut a.1), (&mut b.0, &mut b.1)])? {
                break;
            }
            let ordinal = reader.ordinal();
            let bits = mask.mates(ordinal as usize - 1);
            for (i, (seq, qual)) in pair.iter().enumerate() {
                if bits & (1 << i) != 0 {
                    consume(ordinal, i + 1, seq, qual)?;
                }
            }
        }
        Ok(())
    }

    pub fn export(&self, directory: &Path) -> io::Result<()> {
        if !self.source.has_qualities() {
            return Err(invalid("FASTQ export requires TSR qualities"));
        }
        fs::create_dir_all(directory)?;
        if directory.read_dir()?.next().is_some() {
            return Err(invalid(
                "FASTQ export requires a new or empty output directory",
            ));
        }
        for (id, (name, _)) in self.source.families().enumerate() {
            if !self.has_output(id) {
                continue;
            }
            if Path::new(name).file_name() != Some(name.as_ref()) || name.contains(['/', '\\']) {
                return Err(invalid("invalid TSR family filename"));
            }
            let mut tmp = NamedTempFile::new_in(directory)?;
            {
                let mut out = io::BufWriter::new(&mut tmp);
                self.visit(id, |ordinal, mate, seq, qual| {
                    writeln!(out, "@read_{ordinal}/{mate}")?;
                    out.write_all(seq)?;
                    out.write_all(b"\n+\n")?;
                    out.write_all(qual)?;
                    out.write_all(b"\n")
                })?;
                out.flush()?;
            }
            tmp.persist_noclobber(directory.join(format!("{name}.fq")))
                .map_err(|e| e.error)?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use tempfile::TempDir;

    fn sample() -> (TempDir, Store) {
        let root = tempfile::tempdir().unwrap();
        let dir = root.path().join("sample/filtered_pe");
        fs::create_dir_all(&dir).unwrap();
        let path = dir.join(FILE_NAME);
        let mut writer = Writer::create(
            &path,
            &["a".into(), "b".into(), "c".into()],
            Options {
                share_min: 2,
                ..Options::default()
            },
        )
        .unwrap();
        for i in 0..131 {
            let ids: &[u32] = if i % 2 == 0 { &[0, 1] } else { &[0] };
            writer
                .push(ids, [(b"tNy", b"ABC"), (b"AC", b"II")])
                .unwrap();
        }
        writer.finish().unwrap();
        (root, Store::open(&path, Columns::All).unwrap())
    }

    #[test]
    fn bitmaps_preserve_mate_numbers_order_and_empty_families() {
        for linked in [false, true] {
            let (root, store) = sample();
            let mut keep = Keep::new(store.clone(), linked);
            let mut first = Mask::new(linked);
            let mut second = Mask::new(linked);
            let mut expected = Vec::new();
            for i in 0..131 {
                let bits = if linked { (i % 2) * 3 } else { i % 4 };
                first.push(bits as u8);
                if i % 2 == 0 {
                    second.push(0);
                }
                if bits & 1 != 0 {
                    writeln!(expected, "@read_{}/1\nTNY\n+\nABC", i + 1).unwrap();
                }
                if bits & 2 != 0 {
                    writeln!(expected, "@read_{}/2\nAC\n+\nII", i + 1).unwrap();
                }
            }
            keep.insert(0, first).unwrap();
            keep.insert(1, second).unwrap();
            keep.save(root.path()).unwrap();
            let path = root.path().join(KEEP_FILE);
            let loaded = Keep::open(store, &path).unwrap();
            let dump = root.path().join("dump");
            loaded.export(&dump).unwrap();
            assert_eq!(fs::read(dump.join("a.fq")).unwrap(), expected);
            assert_eq!(fs::metadata(dump.join("b.fq")).unwrap().len(), 0);
            assert!(!dump.join("c.fq").exists());
            assert!(loaded.export(&dump).is_err());
            let seq = Store::open(
                &root.path().join("sample/filtered_pe/reads.tsr"),
                Columns::Sequences,
            )
            .unwrap();
            let sequences = Keep::open(seq, &path).unwrap();
            assert!(sequences.export(&root.path().join("no-qual")).is_err());
            let mut count = 0;
            sequences
                .visit(0, |_, _, _, q| {
                    assert!(q.is_empty());
                    count += 1;
                    Ok(())
                })
                .unwrap();
            assert_eq!(count, expected.iter().filter(|&&b| b == b'@').count());
        }
    }

    #[test]
    fn invalid_keep_headers_lengths_masks_and_checksums_are_rejected() {
        let (root, store) = sample();
        let mut keep = Keep::new(store.clone(), true);
        assert!(keep.insert(0, Mask::new(true)).is_err());
        let mut mask = Mask::new(true);
        for _ in 0..131 {
            mask.push(3);
        }
        keep.insert(0, mask).unwrap();
        keep.save(root.path()).unwrap();
        let path = root.path().join(KEEP_FILE);
        let original = fs::read(&path).unwrap();
        for pos in [0, 4, 8, 12, 13, 14, original.len() - 1] {
            let mut damaged = original.clone();
            damaged[pos] ^= 2;
            fs::write(&path, damaged).unwrap();
            assert!(Keep::open(store.clone(), &path).is_err());
        }
        for len in [0, 13, original.len() - 1, original.len() + 1] {
            let mut damaged = original.clone();
            damaged.resize(len, 0);
            fs::write(&path, damaged).unwrap();
            assert!(Keep::open(store.clone(), &path).is_err());
        }
    }
}
