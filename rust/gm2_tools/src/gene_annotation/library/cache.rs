//! An optional, disposable, sample-level snapshot of ordered library pairs.
//! The pathname hash only selects a file. Compare the entire input identity
//! and verify the compressed stream before exposing any recovered family.
use std::collections::{hash_map::DefaultHasher, BTreeMap};
use std::fs::{self, File};
use std::hash::{Hash, Hasher};
use std::io::{self, Read, Write};
use std::path::{Path, PathBuf};

const MAGIC: &[u8] = b"TipSeek-library-v1-k19-s4\0";

fn field(buf: &mut Vec<u8>, bytes: &[u8]) {
    buf.extend((bytes.len() as u64).to_le_bytes());
    buf.extend_from_slice(bytes);
}

fn identify(buf: &mut Vec<u8>, path: &Path) -> io::Result<()> {
    let real = path.canonicalize()?;
    let m = real.metadata()?;
    field(buf, real.as_os_str().as_encoded_bytes());
    buf.extend(m.len().to_le_bytes());
    buf.extend(
        m.modified()?
            .duration_since(std::time::UNIX_EPOCH)
            .map_err(io::Error::other)?
            .as_nanos()
            .to_le_bytes(),
    );
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        buf.extend(m.dev().to_le_bytes());
        buf.extend(m.ino().to_le_bytes());
        buf.extend(m.ctime().to_le_bytes());
        buf.extend(m.ctime_nsec().to_le_bytes());
    }
    Ok(())
}

pub(super) fn identity(
    panel: &BTreeMap<String, PathBuf>,
    sample: &str,
    mates: &[PathBuf; 2],
) -> io::Result<Vec<u8>> {
    let mut buf = MAGIC.to_vec();
    field(&mut buf, sample.as_bytes());
    for p in mates {
        identify(&mut buf, p)?;
    }
    for (id, p) in panel {
        field(&mut buf, id.as_bytes());
        identify(&mut buf, p)?;
    }
    Ok(buf)
}

pub(super) struct Cache {
    path: PathBuf,
    key: Vec<u8>,
}
#[derive(Debug, PartialEq, Eq, Clone, Copy)]
pub(super) struct Counts {
    pub pairs: usize,
    pub assigned: usize,
    pub words: usize,
}

fn invalid() -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, "invalid library cache")
}
fn number(r: &mut impl Read) -> io::Result<usize> {
    let mut bytes = [0; 8];
    r.read_exact(&mut bytes)?;
    usize::try_from(u64::from_le_bytes(bytes)).map_err(|_| invalid())
}

impl Cache {
    pub fn new(root: &Path, key: Vec<u8>) -> Self {
        let mut h = DefaultHasher::new();
        key.hash(&mut h);
        Self {
            path: root.join(format!("{:016x}.tsl", h.finish())),
            key,
        }
    }

    pub fn matches(&self, key: &[u8]) -> bool {
        self.key == key
    }

    pub fn store(&self, dir: &Path, families: &[&str], counts: Counts) -> io::Result<()> {
        let parent = self.path.parent().unwrap();
        fs::create_dir_all(parent)?;
        let mut tmp = tempfile::NamedTempFile::new_in(parent)?;
        let mut enc = zstd::stream::write::Encoder::new(&mut tmp, 1)?;
        enc.include_checksum(true)?;
        enc.write_all(&self.key)?;
        for n in [counts.pairs, counts.assigned, counts.words] {
            enc.write_all(&(n as u64).to_le_bytes())?;
        }
        for id in families {
            match File::open(dir.join(format!("{id}.pairs"))) {
                Ok(mut f) => {
                    let size = f.metadata()?.len();
                    enc.write_all(&size.to_le_bytes())?;
                    if io::copy(&mut f, &mut enc)? != size {
                        return Err(invalid());
                    }
                }
                Err(e) if e.kind() == io::ErrorKind::NotFound => {
                    enc.write_all(&0u64.to_le_bytes())?
                }
                Err(e) => return Err(e),
            }
        }
        enc.finish()?;
        tmp.persist(&self.path)?;
        Ok(())
    }

    pub fn restore(&self, dir: &Path, families: &[&str]) -> io::Result<Counts> {
        let mut dec = zstd::stream::read::Decoder::new(File::open(&self.path)?)?;
        dec.window_log_max(24)?;
        let mut key = vec![0; self.key.len()];
        dec.read_exact(&mut key)?;
        if !self.matches(&key) {
            return Err(invalid());
        }
        let stats = Counts {
            pairs: number(&mut dec)?,
            assigned: number(&mut dec)?,
            words: number(&mut dec)?,
        };
        if stats.pairs == 0 || stats.assigned > stats.pairs {
            return Err(invalid());
        }
        let parent = dir.parent().unwrap();
        fs::create_dir_all(parent)?;
        let temp = tempfile::tempdir_in(parent)?;
        for id in families {
            let n = number(&mut dec)? as u64;
            if n != 0 {
                let mut file = File::create_new(temp.path().join(format!("{id}.pairs")))?;
                if io::copy(&mut dec.by_ref().take(n), &mut file)? != n {
                    return Err(invalid());
                }
            }
        }
        if dec.read(&mut [0])? != 0 {
            return Err(invalid());
        }
        fs::rename(temp.path(), dir)?;
        Ok(stats)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn compact_pairs_are_ordered_and_only_complete_snapshots_are_published() {
        let tmp = tempfile::tempdir().unwrap();
        let root = tmp.path();
        let mates = [root.join("r1"), root.join("r2")];
        for m in &mates {
            fs::write(m, b"reads").unwrap();
        }
        let panel = BTreeMap::from([("f".into(), root.join("ref"))]);
        fs::write(root.join("ref"), b">f\nACTG").unwrap();
        let key = identity(&panel, "s", &mates).unwrap();
        let cache = Cache::new(root, key.clone());
        let families = ["f", "empty"];
        let counts = Counts {
            pairs: 3,
            assigned: 2,
            words: 15,
        };
        let data = b"AA\tTN\nAC\tGT\n";
        fs::write(root.join("f.pairs"), data).unwrap();
        cache.store(root, &families, counts).unwrap();
        let dest = root.join("restored");
        assert_eq!(cache.restore(&dest, &families).unwrap(), counts);
        assert_eq!(fs::read(dest.join("f.pairs")).unwrap(), data);
        assert!(!dest.join("empty.pairs").exists());
        let mut bytes = fs::read(&cache.path).unwrap();
        let bad = root.join("bad");
        *bytes.last_mut().unwrap() ^= 1;
        fs::write(&cache.path, &bytes).unwrap();
        assert!(cache.restore(&bad, &families).is_err());
        assert!(!bad.exists());
        fs::write(&cache.path, &bytes[..bytes.len() / 2]).unwrap();
        assert!(cache.restore(&bad, &families).is_err());
        assert!(!bad.exists());
        assert_ne!(key, identity(&panel, "other", &mates).unwrap());
        assert_ne!(
            key,
            identity(&panel, "s", &[mates[1].clone(), mates[0].clone()]).unwrap()
        );
        fs::write(root.join("ref"), b">f\nAGGTT").unwrap();
        let other = identity(&panel, "s", &mates).unwrap();
        assert_ne!(key, other);
        fs::write(&mates[1], b"new reads").unwrap();
        assert_ne!(other, identity(&panel, "s", &mates).unwrap());
    }
}
