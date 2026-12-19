//! One ordered reference panel and one backbone per cache entry. Persist
//! only the sample-independent, all-optimal-path coordinates. Homology,
//! bridge support, MSA and sample evidence are always checked separately.
use super::protein_projection::{self, Bridge, ResidueMap};
use std::collections::{hash_map::DefaultHasher, BTreeMap};
use std::hash::{Hash, Hasher};
use std::io::{self, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};

const VERSION: &[u8] = b"TipSeek-projection-v1\0";
const LIMIT: usize = 64 << 20;
static MEMORY: AtomicU64 = AtomicU64::new(0);
static DISK: AtomicU64 = AtomicU64::new(0);
static MISSES: AtomicU64 = AtomicU64::new(0);
static ERRORS: AtomicU64 = AtomicU64::new(0);

pub fn counts() -> [u64; 4] {
    [&MEMORY, &DISK, &MISSES, &ERRORS].map(|v| v.load(Relaxed))
}

type Panel = BTreeMap<String, String>;
type Coordinates = Option<(Vec<Option<usize>>, u32)>;

#[derive(Default)]
pub struct ProjectionCache {
    key: Vec<u8>,
    rows: Vec<Option<Coordinates>>,
    path: Option<PathBuf>,
    loaded: bool,
    dirty: bool,
}

fn key(proteins: &Panel, backbone: &str) -> Vec<u8> {
    let mut bytes = VERSION.to_vec();
    for s in std::iter::once(backbone).chain(proteins.values().map(String::as_str)) {
        bytes.extend((s.len() as u64).to_le_bytes());
        bytes.extend(s.as_bytes());
    }
    bytes
}

impl ProjectionCache {
    pub(super) fn prepare(&mut self, proteins: &Panel, backbone: &str) {
        let dir = std::env::var_os("TIPSEEK_PROJECTION_CACHE")
            .filter(|s| !s.is_empty())
            .map(PathBuf::from);
        self.open(proteins, backbone, dir.as_deref());
    }

    fn open(&mut self, proteins: &Panel, backbone: &str, dir: Option<&Path>) {
        let bytes = key(proteins, backbone);
        if bytes == self.key {
            self.loaded = false;
            return;
        }
        let path = dir.map(|d| {
            // The hash only locates a file. Compare all input bytes on load.
            let mut hash = DefaultHasher::new();
            bytes.hash(&mut hash);
            d.join(format!("{:016x}.tpp", hash.finish()))
        });
        *self = Self {
            key: bytes,
            rows: vec![None; proteins.len()],
            path,
            ..Self::default()
        };
        if let Some(p) = &self.path {
            match self.read(p, proteins, backbone) {
                Ok(rows) => {
                    self.rows = rows;
                    self.loaded = true;
                }
                Err(e) if e.kind() == io::ErrorKind::NotFound => {}
                Err(_) => {
                    ERRORS.fetch_add(1, Relaxed);
                }
            }
        }
    }

    pub(super) fn project(
        &mut self,
        idx: usize,
        source: &str,
        backbone: &str,
        bridges: &mut Vec<Bridge>,
        columns: &mut Vec<Option<usize>>,
    ) -> ResidueMap {
        let slot = &mut self.rows[idx];
        if source == backbone || source.is_empty() || backbone.is_empty() {
            *slot = Some(None);
        } else if slot.is_some() {
            (if self.loaded { &DISK } else { &MEMORY }).fetch_add(1, Relaxed);
        } else {
            MISSES.fetch_add(1, Relaxed);
            *slot = Some(protein_projection::solve(
                source.as_bytes(),
                backbone.as_bytes(),
            ));
            self.dirty = true;
        }
        protein_projection::from_coordinates(
            source,
            backbone,
            bridges,
            columns,
            slot.clone().unwrap(),
        )
    }

    pub(super) fn publish(&mut self) {
        if !self.dirty || self.rows.iter().any(Option::is_none) {
            return;
        }
        self.dirty = false;
        if let Some(p) = &self.path {
            if self.write(p).is_err() {
                ERRORS.fetch_add(1, Relaxed);
            }
        }
    }

    fn write(&self, p: &Path) -> io::Result<()> {
        let mut buf = self.key.clone();
        for row in self.rows.iter().flatten() {
            if let Some((coords, cost)) = row {
                buf.extend(cost.to_le_bytes());
                for pos in coords {
                    buf.extend(pos.map_or(u32::MAX, |j| j as u32).to_le_bytes());
                }
            } else {
                buf.extend(u32::MAX.to_le_bytes());
            }
            if buf.len() + 4 > LIMIT {
                return Err(io::Error::other("projection cache entry too large"));
            }
        }
        buf.extend(crc32fast::hash(&buf).to_le_bytes());
        let dir = p.parent().unwrap();
        std::fs::create_dir_all(dir)?;
        let mut tmp = tempfile::NamedTempFile::new_in(dir)?;
        tmp.write_all(&zstd::bulk::compress(&buf, 1)?)?;
        tmp.persist(p)?;
        Ok(())
    }

    fn read(
        &self,
        p: &Path,
        proteins: &Panel,
        backbone: &str,
    ) -> io::Result<Vec<Option<Coordinates>>> {
        let invalid = || io::Error::new(io::ErrorKind::InvalidData, "invalid projection cache");
        let mut compressed = Vec::new();
        std::fs::File::open(p)?
            .take(LIMIT as u64 + 1)
            .read_to_end(&mut compressed)?;
        if compressed.len() > LIMIT {
            return Err(invalid());
        }
        let max = self.key.len() + 4 + proteins.values().map(|s| 4 + 4 * s.len()).sum::<usize>();
        let buf = zstd::bulk::decompress(&compressed, max.min(LIMIT))?;
        let (body, sum) = buf
            .split_at_checked(buf.len().checked_sub(4).ok_or_else(invalid)?)
            .ok_or_else(invalid)?;
        if sum != crc32fast::hash(body).to_le_bytes() {
            return Err(invalid());
        }
        let mut data = body.strip_prefix(self.key.as_slice()).ok_or_else(invalid)?;
        let mut number = || -> io::Result<u32> {
            let mut bytes = [0; 4];
            data.read_exact(&mut bytes)?;
            Ok(u32::from_le_bytes(bytes))
        };
        let mut rows = Vec::with_capacity(proteins.len());
        for source in proteins.values() {
            let cost = number()?;
            if cost == u32::MAX {
                rows.push(Some(None));
                continue;
            }
            let mut coords = Vec::with_capacity(source.len());
            let mut prev = None;
            for _ in 0..source.len() {
                let j = number()?;
                if j == u32::MAX {
                    coords.push(None);
                    continue;
                }
                if j as usize >= backbone.len() || prev.is_some_and(|v| v >= j) {
                    return Err(invalid());
                }
                prev = Some(j);
                coords.push(Some(j as usize));
            }
            rows.push(Some(Some((coords, cost))));
        }
        if !data.is_empty() {
            return Err(invalid());
        }
        Ok(rows)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn reuse_across_samples_and_processes_checks_full_sequences() {
        let dir = tempfile::tempdir().unwrap();
        let mut panel = Panel::from([
            ("ref".into(), "MKWVTFISLLFLFSSAYSR".into()),
            ("other".into(), "MKWVTFISLAFLFSSAYSR".into()),
            ("repeat".into(), "AAAAAAAAAAAAAAAAAAA".into()),
        ]);
        let backbone = panel["ref"].clone();
        let mut cache = ProjectionCache::default();
        let projections = |cache: &mut ProjectionCache, panel: &Panel| {
            cache.open(panel, &backbone, Some(dir.path()));
            let rows = panel
                .values()
                .enumerate()
                .map(|(i, s)| {
                    let mut cols = vec![];
                    let mut bridges = vec![];
                    let map = cache.project(i, s, &backbone, &mut bridges, &mut cols);
                    (map, cols, bridges)
                })
                .collect::<Vec<_>>();
            cache.publish();
            rows
        };
        let expected = projections(&mut cache, &panel);
        assert_eq!(expected, projections(&mut cache, &panel));
        assert!(!cache.loaded);
        let path = cache.path.clone().unwrap();
        let mut fresh = ProjectionCache::default();
        assert_eq!(expected, projections(&mut fresh, &panel));
        assert!(fresh.loaded);
        panel.insert("other".into(), "MKWVTFISLLFLFSSAYSR".into());
        cache.open(&panel, &backbone, Some(dir.path()));
        assert!(!cache.loaded);
        assert!(cache.read(&path, &panel, &backbone).is_err());
        cache.open(&panel, "X", Some(dir.path()));
        assert!(!cache.loaded);
        std::fs::write(&path, b"truncated").unwrap();
        panel.insert("other".into(), "MKWVTFISLAFLFSSAYSR".into());
        assert_eq!(expected, projections(&mut cache, &panel));
        assert!(!cache.loaded);
        assert!(cache.read(&path, &panel, &backbone).is_ok());
    }
}
