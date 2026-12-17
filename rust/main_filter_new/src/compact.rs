//! Immutable, little-endian dictionaries for canonical 16..=32-mers.
//! GM2K header | sorted records | multi-hit lists | bucket directory |
//! (record count, multi-hit words, bucket bits) | digest of all preceding bytes.
//! The bucket prefix and stored suffix together identify the *entire* key.
use super::*;
use memmap2::Mmap;

pub(super) const VERSION: u16 = 5;
const HEADER: usize = 44;
const FOOTER: usize = 12;
const MULTI: u32 = 1 << 31;
const SHARD_BITS: usize = 12;
const INVALID: &str = "invalid compact dictionary";
const TOO_LARGE: &str = "compact dictionary exceeds 32-bit record or hit offsets";

// Both xor-shifts and multiplication by an odd number modulo 2^(2k) are
// bijections. This is a permutation, not a probabilistic key fingerprint.
#[inline]
fn permute(key: u64, k: usize) -> u64 {
    let x = (key ^ (key >> k)).wrapping_mul(0x9e3779b97f4a7c15) & (u64::MAX >> (64 - 2 * k));
    x ^ (x >> k)
}

#[inline]
fn signature(key: u64) -> u32 {
    let h = (key as u32).wrapping_mul(0x9e3779b9);
    (1 << (h >> 27)) | (1 << ((h >> 22) & 31))
}

#[derive(Debug)]
pub(super) struct Index {
    data: Mmap,
    count: usize,
    k: usize,
    shift: usize,
    width: usize,
    lists: usize,
    directory: usize,
}

#[inline]
fn word(bytes: &[u8], offset: usize) -> u32 {
    u32::from_le_bytes(bytes[offset..offset + 4].try_into().unwrap())
}

#[inline]
fn prefetch(data: &[u8], offset: usize) {
    #[cfg(target_arch = "x86_64")]
    if let Some(byte) = data.get(offset) {
        use std::arch::x86_64::{_mm_prefetch, _MM_HINT_T0};
        // SAFETY: SSE is baseline on x86-64 and the address is within the mapping.
        unsafe { _mm_prefetch((byte as *const u8).cast(), _MM_HINT_T0) };
    }
    #[cfg(not(target_arch = "x86_64"))]
    let _ = (data, offset);
}

impl Index {
    pub(super) fn len(&self) -> usize {
        self.count
    }

    #[inline]
    pub(super) fn collect(&self, key: u64, collector: &mut HitCollector) {
        let key = permute(key, self.k);
        let bucket = self.directory + ((key >> self.shift) as usize) * 8;
        let data = &self.data[..];
        let sig = signature(key);
        if word(data, bucket + 4) & sig != sig {
            return;
        }
        self.collect_bucket(key, bucket, collector);
    }

    // Issue independent directory loads before following any list pointers.
    // Keep the original probe order, including the off-grid terminal window.
    pub(super) fn collect_stride4(
        &self,
        keys: &mut [u64],
        tail: usize,
        collector: &mut HitCollector,
    ) {
        for key in keys.iter_mut() {
            *key = permute(*key, self.k);
            prefetch(
                &self.data,
                self.directory + ((*key >> self.shift) as usize) * 8,
            );
        }
        let mut candidates = [0u8; stride4::MAX_KEYS];
        let mut n = 0;
        for (i, &key) in keys.iter().enumerate() {
            let bucket = self.directory + ((key >> self.shift) as usize) * 8;
            let sig = signature(key);
            if word(&self.data, bucket + 4) & sig == sig {
                prefetch(
                    &self.data,
                    HEADER + word(&self.data, bucket) as usize * self.width,
                );
                candidates[n] = i as u8;
                n += 1;
            }
        }
        for &i in &candidates[..n] {
            let key = keys[i as usize];
            let bucket = self.directory + ((key >> self.shift) as usize) * 8;
            collector.position = collector.origin + (i as usize * 4).min(tail);
            self.collect_bucket(key, bucket, collector);
        }
    }

    #[inline]
    fn collect_bucket(&self, key: u64, bucket: usize, collector: &mut HitCollector) {
        let data = &self.data[..];
        let start = word(data, bucket) as usize;
        let end = word(data, bucket + 8) as usize;
        for i in start..end {
            let pos = HEADER + i * self.width;
            if word(data, pos) != key as u32 {
                continue;
            }
            if self.width == 12 && word(data, pos + 4) != (key >> 32) as u32 {
                continue;
            }
            let value = word(data, pos + self.width - 4);
            if value & MULTI == 0 {
                collector.mark(value as usize);
            } else {
                let first = self.lists + (value & !MULTI) as usize * 4;
                let count = word(data, first) as usize;
                for j in 0..count {
                    collector.mark(word(data, first + 4 + j * 4) as usize);
                }
            }
            return;
        }
    }
}

pub(super) fn load(
    path: &Path,
    k: usize,
    hash: &[u8; 32],
    names: Vec<String>,
) -> AppResult<KmerIndex> {
    let file = File::open(path).map_err(|e| e.to_string())?;
    // SAFETY: dictionaries are immutable after publication. Writers always
    // create a separate file and rename it, never truncate a mapped inode.
    let data = unsafe { Mmap::map(&file) }.map_err(|e| e.to_string())?;
    if data.len() < HEADER + FOOTER + 32
        || &data[..4] != CACHE_MAGIC
        || data[4..6] != VERSION.to_le_bytes()
        || data[6..8] != FLAG_CANONICAL_KMERS.to_le_bytes()
        || word(&data, 8) as usize != k
        || &data[12..HEADER] != hash
    {
        return Err("dictionary header or reference-content hash does not match".into());
    }
    let footer = data.len() - 32 - FOOTER;
    let count = word(&data, footer) as usize;
    let words = word(&data, footer + 4) as usize;
    let bits = word(&data, footer + 8) as usize;
    if bits > 30 || bits >= 2 * k {
        return Err(INVALID.into());
    }
    let shift = 2 * k - bits;
    let width = if shift <= 32 { 8 } else { 12 };
    let lists = HEADER
        .checked_add(count.checked_mul(width).ok_or(INVALID)?)
        .ok_or(INVALID)?;
    let directory = lists
        .checked_add(words.checked_mul(4).ok_or(INVALID)?)
        .ok_or(INVALID)?;
    let dir_bytes = ((1usize << bits) + 1).checked_mul(8).ok_or(INVALID)?;
    if directory.checked_add(dir_bytes) != Some(footer)
        || word(&data, directory) != 0
        || word(&data, footer - 8) as usize != count
        || Sha256::digest(&data[..footer + FOOTER])[..] != data[footer + FOOTER..]
    {
        return Err(INVALID.into());
    }
    let mapped = Index {
        data,
        count,
        k,
        shift,
        width,
        lists,
        directory,
    };
    let mut index = KmerIndex::new(k, names);
    index.store = KmerStore::Mapped(mapped);
    Ok(index)
}

// Hash buffered blocks, not individual records.
struct Writer(File, Sha256);
impl Write for Writer {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let n = self.0.write(buf)?;
        self.1.update(&buf[..n]);
        Ok(n)
    }
    fn flush(&mut self) -> io::Result<()> {
        self.0.flush()
    }
}

pub(super) fn build(
    path: &Path,
    k: usize,
    paths: &[PathBuf],
    names: Vec<String>,
) -> AppResult<KmerIndex> {
    if names.len() >= MULTI as usize {
        return Err(TOO_LARGE.into());
    }
    if let Some(parent) = path.parent().filter(|p| !p.as_os_str().is_empty()) {
        fs::create_dir_all(parent).map_err(|e| e.to_string())?;
    }
    let mut temp = path.as_os_str().to_owned();
    temp.push(format!(".tmp.{}", process::id()));
    let temp = PathBuf::from(temp);
    let file = File::create_new(&temp).map_err(|e| e.to_string())?;
    let result = (|| {
        // A 21-mer and its reference ID usually fit together in one word.
        let id_bits = (usize::BITS - (names.len() - 1).leading_zeros()) as usize;
        let hash = if 2 * k + id_bits <= 64 {
            encode::<u64>(file, k, paths, &names, id_bits)?
        } else {
            encode::<u128>(file, k, paths, &names, id_bits)?
        };
        let index = load(&temp, k, &hash, names)?;
        fs::rename(&temp, path).map_err(|e| e.to_string())?;
        Ok(index)
    })();
    if result.is_err() {
        let _ = fs::remove_file(temp);
    }
    result
}

fn encode<T: Ord + Copy + Into<u128> + TryFrom<u128>>(
    file: File,
    k: usize,
    paths: &[PathBuf],
    names: &[String],
    id_bits: usize,
) -> AppResult<[u8; 32]> {
    // Partition first so that sorts stay cache-local. Release each shard as
    // soon as its sorted records have been streamed to the temporary file.
    let mut shards = vec![Vec::<T>::new(); 1 << SHARD_BITS];
    let hash = visit_sequences(paths, names, true, |id, sequence| {
        short_kmers(sequence, k, |key| {
            let key = permute(key, k);
            let pair = ((key as u128) << id_bits) | id as u128;
            let shard = &mut shards[(key >> (2 * k - SHARD_BITS)) as usize];
            shard.push(T::try_from(pair).ok().expect("checked key and ID widths"));
        });
    })?
    .unwrap();
    let entries = shards.iter().map(Vec::len).sum::<usize>();
    let bits = entries.div_ceil(12).max(2).ilog2() as usize + 1;
    if bits > 30 {
        return Err(TOO_LARGE.into());
    }
    let shift = 2 * k - bits;
    let mut buckets = vec![[0u32; 2]; (1 << bits) + 1];
    let mut hits = Vec::<u32>::new();
    let mut count = 0_u32;
    let mut out = BufWriter::with_capacity(1024 * 1024, Writer(file, Sha256::new()));
    let id_mask = (1u128 << id_bits) - 1;
    let write = || -> io::Result<()> {
        out.write_all(CACHE_MAGIC)?;
        write_u16(&mut out, VERSION)?;
        write_u16(&mut out, FLAG_CANONICAL_KMERS)?;
        write_u32(&mut out, k as u32)?;
        out.write_all(&hash)?;
        for mut shard in shards {
            shard.sort_unstable();
            shard.dedup();
            let mut rest = &shard[..];
            while let Some(first) = rest.first() {
                let key = ((*first).into() >> id_bits) as u64;
                let mut n = 1;
                while n < rest.len() && (rest[n].into() >> id_bits) as u64 == key {
                    n += 1;
                }
                let value = if n == 1 {
                    ((*first).into() & id_mask) as u32
                } else {
                    if hits.len() >= MULTI as usize {
                        return Err(io::Error::other(TOO_LARGE));
                    }
                    let offset = hits.len() as u32;
                    hits.push(n as u32);
                    hits.extend(rest[..n].iter().map(|&v| (v.into() & id_mask) as u32));
                    MULTI | offset
                };
                count = count
                    .checked_add(1)
                    .ok_or_else(|| io::Error::other(TOO_LARGE))?;
                let bucket = &mut buckets[(key >> shift) as usize];
                bucket[0] += 1;
                bucket[1] |= signature(key);
                if shift <= 32 {
                    write_u32(&mut out, key as u32)?;
                } else {
                    write_u64(&mut out, key)?;
                }
                write_u32(&mut out, value)?;
                rest = &rest[n..];
            }
        }
        let words = u32::try_from(hits.len()).map_err(|_| io::Error::other(TOO_LARGE))?;
        for v in hits {
            write_u32(&mut out, v)?;
        }
        let mut offset = 0;
        for [length, signature] in buckets {
            write_u32(&mut out, offset)?;
            write_u32(&mut out, signature)?;
            offset += length;
        }
        write_u32(&mut out, count)?;
        write_u32(&mut out, words)?;
        write_u32(&mut out, bits as u32)?;
        let Writer(mut file, hasher) = out.into_inner().map_err(|e| e.into_error())?;
        file.write_all(&hasher.finalize())
    };
    write().map_err(|e| e.to_string())?;
    Ok(hash)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture(label: &str) -> (PathBuf, PathBuf) {
        let dir = env::temp_dir().join(format!("tipseek-compact-{label}-{}", process::id()));
        fs::create_dir_all(dir.join("refs")).unwrap();
        let dict = dir.join("cache.dict");
        (dir, dict)
    }

    #[test]
    fn mapped_and_owned_agree_on_every_key_and_hit_order() {
        let (root, dict) = fixture("roundtrip");
        let refs = root.join("refs");
        let mut seed = 7_u64;
        let mut dna = || -> String {
            (0..12_000)
                .map(|_| {
                    seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                    b"ACGT"[(seed >> 62) as usize] as char
                })
                .collect()
        };
        let shared = dna();
        for id in 0..5 {
            fs::write(
                refs.join(format!("{id}.fa")),
                format!(">a\n{shared}N{shared}\n>b\n{}\n", dna()),
            )
            .unwrap();
        }
        let (paths, names) = reference_files(&refs).unwrap();
        for k in [16, 21, 22, 23, 31, 32] {
            let (owned, hash) = build_index(&refs, k, true).unwrap();
            let built = build(&dict, k, &paths, names.clone()).unwrap();
            let loaded = load(&dict, k, &hash.unwrap(), names.clone()).unwrap();
            assert_eq!(built.len(), owned.len());
            assert_eq!(loaded.len(), owned.len());
            let KmerStore::Short(map) = &owned.store else {
                panic!()
            };
            let mut actual = HitCollector::new(5);
            for (&key, hits) in map {
                actual.begin();
                loaded.collect_short(key, &mut actual);
                assert_eq!(actual.hits, owned.hit_slice(hits));
            }
            // The span filter depends on exact offsets, not just membership.
            for length in [k, k + 3, 149, 150, 151, 256, 257] {
                for ambiguous in [false, true] {
                    let mut read = shared.as_bytes()[..length].to_vec();
                    if ambiguous {
                        read[length / 2] = b'N';
                    }
                    let collect = |index: &KmerIndex| {
                        let mut c = HitCollector::new(5);
                        c.minimum_span = k + 7;
                        c.begin();
                        collect_fragment_hits(index, &[], &read, Some(&read), 4, &mut c);
                        (c.hits, c.first, c.last)
                    };
                    assert_eq!(collect(&loaded), collect(&owned));
                }
            }
            let mut expected = HitCollector::new(5);
            for read in [dna(), shared.clone()] {
                for step in [1, 4, 17] {
                    actual.begin();
                    expected.begin();
                    loaded.collect_hits(read.as_bytes(), step, &mut actual);
                    owned.collect_hits(read.as_bytes(), step, &mut expected);
                    assert_eq!(actual.hits, expected.hits);
                }
            }
        }
        fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn empty_single_reference_and_atomic_replacement() {
        let (root, dict) = fixture("replacement");
        let refs = root.join("refs");
        let reference = refs.join("one.fa");
        fs::write(&reference, ">first\nNNNN\n").unwrap();
        let (paths, names) = reference_files(&refs).unwrap();
        let empty = build(&dict, 32, &paths, names.clone()).unwrap();
        assert_eq!(empty.len(), 0);
        let old_hash = visit_sequences(&paths, &names, true, |_, _| {})
            .unwrap()
            .unwrap();
        fs::write(&reference, format!(">changed\n{}\n", "A".repeat(100))).unwrap();
        let changed = build(&dict, 32, &paths, names.clone()).unwrap();
        assert_eq!(changed.len(), 1);
        assert!(load(&dict, 32, &old_hash, names.clone()).is_err());
        let mut hits = HitCollector::new(1);
        hits.begin();
        empty.collect_short(0, &mut hits);
        assert!(hits.hits.is_empty());
        changed.collect_short(0, &mut hits);
        assert_eq!(hits.hits, [0]);
        drop((empty, changed));
        let hash = visit_sequences(&paths, &names, true, |_, _| {})
            .unwrap()
            .unwrap();
        assert!(load(&dict, 31, &hash, names.clone()).is_err());
        let mut bytes = fs::read(&dict).unwrap();
        bytes[HEADER] ^= 1;
        fs::write(&dict, &bytes).unwrap();
        assert!(load(&dict, 32, &hash, names.clone()).is_err());
        fs::write(&dict, &bytes[..HEADER]).unwrap();
        assert!(load(&dict, 32, &hash, names).is_err());
        fs::remove_dir_all(root).unwrap();
    }
}
