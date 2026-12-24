//! Immutable, little-endian dictionaries for canonical 16..=32-mers.
//! GM2K header | sorted records | multi-hit lists | bucket directory |
//! (record count, multi-hit words, bucket bits) | digest of all preceding bytes.
//! The bucket prefix and stored suffix together identify the *entire* key.
use super::*;
use memmap2::Mmap;

pub(super) const VERSION: u16 = 7;
const HEADER: usize = 44;
const FOOTER: usize = 12;
const MULTI: u32 = 1 << 31;
const SHARD_BITS: usize = 12;
const INVALID: &str = "invalid compact dictionary";
const TOO_LARGE: &str = "compact dictionary exceeds 32-bit record or hit offsets";

// One cache line: base (4), zero start and six cumulative ends (7),
// padding (5), then six aligned 64-bit signatures. If any group exceeds
// 255 records, use absolute offsets and the same signatures throughout.
const GROUP: usize = 6;
const SIG_BASE: usize = 16;
const WIDE_STRIDE: usize = 12;
const WIDE: u32 = 1 << 31;

fn record_width(shift: usize, names: usize, words: usize) -> usize {
    // Low bits: exact suffix. Next bit: shared list flag. Remaining
    // bits: reference ID or word offset. Use the full record for long keys.
    let payload = names.max(words).saturating_sub(1);
    let bits = (usize::BITS - payload.leading_zeros()) as usize;
    match (shift + 1 + bits).div_ceil(8) {
        n @ 1..=8 => n,
        _ => 12,
    }
}

pub(super) const MULTIPLIER: u64 = 0x9e3779b97f4a7c15;

// Both xor-shifts and multiplication by an odd number modulo 2^(2k) are
// bijections. This is a permutation, not a probabilistic key fingerprint.
#[inline]
pub(super) fn permute(key: u64, k: usize) -> u64 {
    let x = (key ^ (key >> k)).wrapping_mul(MULTIPLIER) & (u64::MAX >> (64 - 2 * k));
    x ^ (x >> k)
}

#[inline]
fn signature(key: u64) -> u64 {
    // Four six-bit slices select bits in the same word. Collisions only
    // trigger extra exact comparisons, never a match on their own.
    let h = (key as u32).wrapping_mul(0x9e3779b9);
    (1 << (h >> 26)) | (1 << ((h >> 20) & 63)) | (1 << ((h >> 14) & 63)) | (1 << ((h >> 8) & 63))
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
    wide: bool,
    suffix_mask: u64,
    value_mask: u32,
}

#[inline]
fn word(bytes: &[u8], offset: usize) -> u32 {
    u32::from_le_bytes(bytes[offset..offset + 4].try_into().unwrap())
}

#[inline]
fn double_word(bytes: &[u8], offset: usize) -> u64 {
    u64::from_le_bytes(bytes[offset..offset + 8].try_into().unwrap())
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

// Hold several independent reads while their directory cache lines arrive.
// A partial or ambiguous read always falls back as a whole fragment.
#[derive(Default)]
pub(super) struct Probes {
    keys: Vec<Query>,
    matches: Vec<(u64, usize, (usize, usize))>,
}

struct Query {
    key: u64,
    position: usize,
}

impl Probes {
    pub fn clear(&mut self) {
        self.keys.clear();
        self.matches.clear();
    }

    fn append(&mut self, index: &Index, dna: &[u8], origin: usize) -> Option<()> {
        if dna.len() < index.k {
            return Some(());
        }
        if dna.len() > stride4::MAX_BASES {
            return None;
        }
        let tail = dna.len() - index.k;
        self.keys.reserve(tail.div_ceil(4) + 1);
        let mut offset = 0;
        stride4::generate::<true>(dna, index.k, |key| {
            self.keys.push(Query {
                key,
                position: origin + offset.min(tail),
            });
            offset += 4;
        })?;
        Some(())
    }

    pub fn add_pair(
        &mut self,
        index: &Index,
        a: &[u8],
        b: &[u8],
    ) -> Option<std::ops::Range<usize>> {
        let start = self.keys.len();
        if self.append(index, a, 0).is_none() || self.append(index, b, a.len() + index.k).is_none()
        {
            self.keys.truncate(start);
            return None;
        }
        Some(start..self.keys.len())
    }

    // Close the batch only between fragments. Read lengths and the number
    // of eligible windows determine how many pairs fit the lookahead.
    pub fn full(&self, index: &Index) -> bool {
        let limit = if index.len() >= 1 << 20 { 256 } else { 128 };
        self.keys.len() >= limit
    }

    pub fn probe_batch<'a>(
        &mut self,
        index: &Index,
        ranges: impl Iterator<Item = &'a mut std::ops::Range<usize>>,
    ) {
        // All six signatures in a compact group live on the same line.
        // Prefetch its base without computing the individual slot twice.
        for q in &self.keys {
            let bucket = (q.key >> index.shift) as usize;
            let offset = if index.wide {
                bucket * WIDE_STRIDE + 4
            } else {
                bucket / GROUP * 64
            };
            prefetch(&index.data, index.directory + offset);
        }
        for range in ranges {
            let start = self.matches.len();
            for q in &self.keys[range.clone()] {
                if let Some(bounds) = index.candidate(q.key) {
                    self.matches.push((q.key, q.position, bounds));
                }
            }
            *range = start..self.matches.len();
        }
    }

    pub fn collect(
        &self,
        index: &Index,
        range: std::ops::Range<usize>,
        collector: &mut HitCollector,
    ) {
        collector.required_span = collector.minimum_span.saturating_sub(index.k);
        for &(key, pos, bounds) in &self.matches[range] {
            collector.position = pos;
            index.collect_bucket(key, bounds, collector);
        }
        collector.filter_span(index.k);
    }
}

impl Index {
    pub(super) fn len(&self) -> usize {
        self.count
    }

    #[inline]
    fn signature_pos(&self, key: u64) -> usize {
        let bucket = (key >> self.shift) as usize;
        if self.wide {
            self.directory + bucket * WIDE_STRIDE + 4
        } else {
            self.directory + bucket / GROUP * 64 + SIG_BASE + bucket % GROUP * 8
        }
    }

    #[inline]
    fn bounds(&self, pos: usize) -> (usize, usize) {
        if self.wide {
            return (
                word(&self.data, pos - 4) as usize,
                word(&self.data, pos + 8) as usize,
            );
        }
        let line = pos & !63;
        let i = (pos - line - SIG_BASE) / 8;
        let base = word(&self.data, line) as usize;
        (
            base + self.data[line + 4 + i] as usize,
            base + self.data[line + 5 + i] as usize,
        )
    }

    #[inline]
    fn candidate(&self, key: u64) -> Option<(usize, usize)> {
        let pos = self.signature_pos(key);
        let sig = signature(key);
        if double_word(&self.data, pos) & sig != sig {
            return None;
        }
        let bounds = self.bounds(pos);
        prefetch(&self.data, HEADER + bounds.0 * self.width);
        Some(bounds)
    }

    #[inline]
    pub(super) fn collect(&self, key: u64, collector: &mut HitCollector) {
        let key = permute(key, self.k);
        if let Some(bounds) = self.candidate(key) {
            self.collect_bucket(key, bounds, collector);
        }
    }

    pub(super) fn collect_stride4(
        &self,
        keys: &mut [u64],
        tail: usize,
        collector: &mut HitCollector,
    ) {
        for key in keys.iter_mut() {
            *key = permute(*key, self.k);
            prefetch(&self.data, self.signature_pos(*key));
        }
        // Keep the single-read path pipelined for text output, fallback
        // panels and pairs in which only one mate fits the fast path.
        let mut candidates = [(0, (0, 0)); stride4::MAX_KEYS];
        let mut n = 0;
        for (i, &key) in keys.iter().enumerate() {
            if let Some(bounds) = self.candidate(key) {
                candidates[n] = (i, bounds);
                n += 1;
            }
        }
        for &(i, bounds) in &candidates[..n] {
            collector.position = collector.origin + (i * 4).min(tail);
            self.collect_bucket(keys[i], bounds, collector);
        }
    }

    #[inline]
    fn collect_bucket(&self, key: u64, (start, end): (usize, usize), collector: &mut HitCollector) {
        let data = &self.data[..];
        let suffix = key & self.suffix_mask;
        // Check the byte range once. The seven trailing bytes allow the last
        // packed record to be read as a word even at the end of the table.
        // They belong to padding, subsequent records, lists or the directory.
        let mut records = &data[HEADER + start * self.width..HEADER + end * self.width + 7];
        while records.len() >= 8 {
            let packed = double_word(records, 0);
            if packed & self.suffix_mask != suffix {
                records = &records[self.width..];
                continue;
            }
            let value = if self.width == 12 {
                word(records, 8)
            } else {
                (((packed >> self.shift) as u32) & self.value_mask).rotate_right(1)
            };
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
    let layout = word(&data, footer + 8);
    let bits = (layout & !WIDE) as usize;
    let wide = layout & WIDE != 0;
    if bits == 0 || bits > 30 || bits >= 2 * k {
        return Err(INVALID.into());
    }
    let shift = 2 * k - bits;
    let width = record_width(shift, names.len(), words);
    let lists = HEADER
        .checked_add(count.checked_mul(width).ok_or(INVALID)?)
        .ok_or(INVALID)?;
    let directory = lists
        .checked_add(words.checked_mul(4).ok_or(INVALID)?)
        .ok_or(INVALID)?;
    let directory = directory.checked_next_multiple_of(64).ok_or(INVALID)?;
    let n = 1usize << bits;
    let dir_bytes = if wide {
        (n + 1).checked_mul(WIDE_STRIDE)
    } else {
        n.div_ceil(GROUP).checked_mul(64)
    }
    .ok_or(INVALID)?;
    if directory.checked_add(dir_bytes) != Some(footer)
        || word(&data, directory) != 0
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
        wide,
        suffix_mask: (1u64 << shift) - 1,
        value_mask: u32::MAX >> (32 - (width * 8 - shift).min(32)),
    };
    if mapped
        .bounds(mapped.signature_pos(((n - 1) as u64) << shift))
        .1
        != count
    {
        return Err(INVALID.into());
    }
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
        let id_bits = (usize::BITS - (names.len() - 1).leading_zeros()) as usize;
        let bits = 2 * k + id_bits;
        let hash = if bits <= SHARD_BITS + 48 {
            encode::<Packed>(file, k, paths, &names, id_bits)?
        } else if bits <= 64 {
            encode::<u64>(file, k, paths, &names, id_bits)?
        } else {
            encode::<u128>(file, k, paths, &names, id_bits)?
        };
        let profile = Profile::start();
        let index = load(&temp, k, &hash, names)?;
        profile.end("load");
        fs::rename(&temp, path).map_err(|e| e.to_string())?;
        Ok(index)
    })();
    if result.is_err() {
        let _ = fs::remove_file(temp);
    }
    result
}

// The shard number supplies the high bits of the permuted key. Only
// temporary records use this representation. V7 records retain all bits.
trait Pair: Copy {
    fn pack(pair: u128) -> Self;
    fn unpack(self) -> u128;
    fn sort_unique(shard: &mut Vec<Self>, scratch: &mut Vec<u64>);
}

#[derive(Clone, Copy)]
struct Packed([u8; 6]);

impl Pair for Packed {
    #[inline]
    fn pack(pair: u128) -> Self {
        Self((pair as u64).to_le_bytes()[..6].try_into().unwrap())
    }
    #[inline]
    fn unpack(self) -> u128 {
        let mut b = [0u8; 8];
        b[..6].copy_from_slice(&self.0);
        u64::from_le_bytes(b) as u128
    }
    fn sort_unique(shard: &mut Vec<Self>, scratch: &mut Vec<u64>) {
        scratch.clear();
        scratch.extend(shard.iter().map(|p| p.unpack() as u64));
        scratch.sort_unstable();
        scratch.dedup();
        shard.truncate(scratch.len());
        for (p, v) in shard.iter_mut().zip(scratch.iter()) {
            *p = Self::pack(*v as u128);
        }
    }
}

impl<T: Copy + Ord + Into<u128> + TryFrom<u128>> Pair for T {
    fn pack(pair: u128) -> Self {
        T::try_from(pair).ok().expect("checked key and ID widths")
    }
    fn unpack(self) -> u128 {
        self.into()
    }
    fn sort_unique(shard: &mut Vec<Self>, _: &mut Vec<u64>) {
        shard.sort_unstable();
        shard.dedup();
    }
}

// Bucket groups can cross shard boundaries. Encode them in order in small
// blocks as the shards are consumed, without full lengths/signatures arrays.
// The file requires all directory bytes to follow the multi-hit words.
struct Directory {
    wide: bool,
    blocks: Vec<Vec<u8>>,
    lengths: [u32; GROUP],
    signatures: [u64; GROUP],
    start: usize,
    offset: u32,
}

impl Directory {
    fn new(wide: bool) -> Self {
        Self {
            wide,
            blocks: Vec::new(),
            lengths: [0; GROUP],
            signatures: [0; GROUP],
            start: 0,
            offset: 0,
        }
    }

    #[inline]
    fn add(&mut self, bucket: usize, key: u64) {
        while bucket >= self.start + GROUP {
            self.flush_group(GROUP);
        }
        self.lengths[bucket - self.start] += 1;
        self.signatures[bucket - self.start] |= signature(key);
    }

    fn flush_group(&mut self, n: usize) {
        const BLOCK: usize = 64 * 1024;
        if self
            .blocks
            .last()
            .is_none_or(|b| b.len() + GROUP * WIDE_STRIDE > BLOCK)
        {
            self.blocks.push(Vec::with_capacity(BLOCK));
        }
        let buf = self.blocks.last_mut().unwrap();
        if self.wide {
            for i in 0..n {
                buf.extend_from_slice(&self.offset.to_le_bytes());
                buf.extend_from_slice(&self.signatures[i].to_le_bytes());
                self.offset += self.lengths[i];
            }
        } else {
            let mut line = [0u8; 64];
            line[..4].copy_from_slice(&self.offset.to_le_bytes());
            let mut used = 0;
            for i in 0..n {
                used += self.lengths[i];
                debug_assert!(used <= 255);
                line[5 + i] = used as u8;
                let pos = SIG_BASE + i * 8;
                line[pos..pos + 8].copy_from_slice(&self.signatures[i].to_le_bytes());
            }
            self.offset += used;
            buf.extend_from_slice(&line);
        }
        self.lengths.fill(0);
        self.signatures.fill(0);
        self.start += n;
    }

    fn write(mut self, out: &mut impl Write, buckets: usize, count: u32) -> io::Result<()> {
        while self.start < buckets {
            self.flush_group((buckets - self.start).min(GROUP));
        }
        debug_assert_eq!(self.offset, count);
        for block in self.blocks {
            out.write_all(&block)?;
        }
        if self.wide {
            write_u32(out, count)?;
            write_u64(out, 0)?;
        }
        Ok(())
    }
}

fn encode<T: Pair>(
    file: File,
    k: usize,
    paths: &[PathBuf],
    names: &[String],
    id_bits: usize,
) -> AppResult<[u8; 32]> {
    let profile = Profile::start();
    let local_bits = 2 * k - SHARD_BITS;
    let mut shards = vec![Vec::<T>::new(); 1 << SHARD_BITS];
    let hash = visit_sequences(paths, names, true, |id, sequence| {
        short_kmers(sequence, k, |key| {
            let key = permute(key, k);
            let pair = ((key as u128) << id_bits) | id as u128;
            shards[(key >> local_bits) as usize].push(T::pack(pair));
        });
    })?
    .unwrap();
    let entries = shards.iter().map(Vec::len).sum::<usize>();
    let bits = entries.div_ceil(12).max(2).ilog2() as usize + 1;
    if bits > 30 {
        return Err(TOO_LARGE.into());
    }
    let shift = 2 * k - bits;
    profile.end("collect");
    let profile = Profile::start();
    let mut scratch = Vec::new();
    for shard in &mut shards {
        T::sort_unique(shard, &mut scratch);
    }
    drop(scratch);
    profile.end("sort_dedup");
    let profile = Profile::start();
    // Select the V7 directory layout and record width before emitting any
    // records. Distinct keys, not raw windows, determine group occupancy.
    let mut words = 0usize;
    let (mut last, mut used, mut wide) = (0, 0usize, false);
    for (i, shard) in shards.iter().enumerate() {
        let prefix = (i as u64) << local_bits;
        for group in shard.chunk_by(|a, b| (a.unpack() >> id_bits) == (b.unpack() >> id_bits)) {
            if group.len() > 1 {
                words += group.len() + 1;
            }
            if !wide {
                let key = prefix | (group[0].unpack() >> id_bits) as u64;
                let line = (key >> shift) as usize / GROUP;
                if line != last {
                    used = 0;
                    last = line;
                }
                used += 1;
                wide = used > 255;
            }
        }
    }
    if words > u32::MAX as usize {
        return Err(TOO_LARGE.into());
    }
    profile.end("layout");
    let profile = Profile::start();
    let width = record_width(shift, names.len(), words);
    let mask = (1u64 << shift) - 1;
    let mut directory = Directory::new(wide);
    let mut hits = Vec::<u32>::with_capacity(words);
    let mut count = 0_u32;
    let mut out = BufWriter::with_capacity(1024 * 1024, Writer(file, Sha256::new()));
    let id_mask = (1u128 << id_bits) - 1;
    let write = || -> io::Result<()> {
        out.write_all(CACHE_MAGIC)?;
        write_u16(&mut out, VERSION)?;
        write_u16(&mut out, FLAG_CANONICAL_KMERS)?;
        write_u32(&mut out, k as u32)?;
        out.write_all(&hash)?;
        for (i, shard) in shards.into_iter().enumerate() {
            let prefix = (i as u64) << local_bits;
            let mut rest = &shard[..];
            while let Some(first) = rest.first() {
                let local = (first.unpack() >> id_bits) as u64;
                let key = prefix | local;
                let mut n = 1;
                while n < rest.len() && (rest[n].unpack() >> id_bits) as u64 == local {
                    n += 1;
                }
                let value = if n == 1 {
                    (first.unpack() & id_mask) as u32
                } else {
                    if hits.len() >= MULTI as usize {
                        return Err(io::Error::other(TOO_LARGE));
                    }
                    let offset = hits.len() as u32;
                    hits.push(n as u32);
                    hits.extend(rest[..n].iter().map(|v| (v.unpack() & id_mask) as u32));
                    MULTI | offset
                };
                count = count
                    .checked_add(1)
                    .ok_or_else(|| io::Error::other(TOO_LARGE))?;
                directory.add((key >> shift) as usize, key);
                if width == 12 {
                    write_u64(&mut out, key)?;
                    write_u32(&mut out, value)?;
                } else {
                    let packed = key & mask | (u64::from(value.rotate_left(1)) << shift);
                    out.write_all(&packed.to_le_bytes()[..width])?;
                }
                rest = &rest[n..];
            }
        }
        let words = u32::try_from(hits.len()).map_err(|_| io::Error::other(TOO_LARGE))?;
        for v in hits {
            write_u32(&mut out, v)?;
        }
        let end = HEADER + count as usize * width + words as usize * 4;
        out.write_all(&[0; 64][..end.next_multiple_of(64) - end])?;
        profile.end("encode_with_buckets");
        let profile = Profile::start();
        directory.write(&mut out, 1 << bits, count)?;
        write_u32(&mut out, count)?;
        write_u32(&mut out, words)?;
        write_u32(&mut out, bits as u32 | if wide { WIDE } else { 0 })?;
        let Writer(mut file, hasher) = out.into_inner().map_err(|e| e.into_error())?;
        file.write_all(&hasher.finalize())?;
        profile.end("directory_write");
        Ok(())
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
    fn packed_shards_preserve_v7_bytes_at_the_bit_limit() {
        let (root, expected) = fixture("packed-width");
        let refs = root.join("refs");
        let mut seed = 31u64;
        let dna: String = (0..48_000)
            .map(|_| {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                b"ACGT"[(seed >> 62) as usize] as char
            })
            .collect();
        for id in 0..4 {
            fs::write(
                refs.join(format!("{id}.fa")),
                format!(">shared\n{dna}N{dna}\n"),
            )
            .unwrap();
        }
        let (paths, names) = reference_files(&refs).unwrap();
        let actual = root.join("actual.dict");
        // 29-mer + two ID bits - 12 shard bits leaves exactly 48.
        // Also exercise partial prefixes, native u64 and u128 fallback.
        for k in [16, 21, 29, 30, 31, 32] {
            let hash =
                encode::<u128>(File::create(&expected).unwrap(), k, &paths, &names, 2).unwrap();
            let index = build(&actual, k, &paths, names.clone()).unwrap();
            let baseline = load(&expected, k, &hash, names.clone()).unwrap();
            assert_eq!(index.len(), baseline.len());
            assert!(
                fs::read(&actual).unwrap() == fs::read(&expected).unwrap(),
                "k={k}"
            );
        }
        fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn directory_blocks_preserve_empty_buckets_padding_and_wide_sentinel() {
        let buckets = 1 << 15;
        for wide in [false, true] {
            let mut dir = Directory::new(wide);
            let mut counts = vec![0u32; buckets];
            let mut sigs = vec![0u64; buckets];
            for (i, n) in [
                (0, 1),
                (5, 3),
                (6, 2),
                (6143, 1),
                (6144, if wide { 256 } else { 4 }),
                (buckets - 1, 7),
            ] {
                for v in 0..n {
                    let key = (i * 500 + v) as u64;
                    dir.add(i, key);
                    counts[i] += 1;
                    sigs[i] |= signature(key);
                }
            }
            let total = counts.iter().sum();
            let mut got = Vec::new();
            dir.write(&mut got, buckets, total).unwrap();
            let mut offset = 0u32;
            let mut expected = Vec::new();
            if wide {
                for (count, sig) in counts.into_iter().zip(sigs).chain([(0, 0)]) {
                    expected.extend_from_slice(&offset.to_le_bytes());
                    expected.extend_from_slice(&sig.to_le_bytes());
                    offset += count;
                }
            } else {
                for (lens, sigs) in counts.chunks(GROUP).zip(sigs.chunks(GROUP)) {
                    let mut line = [0; 64];
                    line[..4].copy_from_slice(&offset.to_le_bytes());
                    let mut used = 0u32;
                    for (j, (&n, sig)) in lens.iter().zip(sigs).enumerate() {
                        used += n;
                        line[5 + j] = u8::try_from(used).unwrap();
                        let pos = SIG_BASE + j * 8;
                        line[pos..pos + 8].copy_from_slice(&sig.to_le_bytes());
                    }
                    expected.extend_from_slice(&line);
                    offset += used;
                }
            }
            assert_eq!(offset, total);
            assert!(got == expected);
        }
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
            let KmerStore::Mapped(mapped) = &loaded.store else {
                panic!()
            };
            let seq = shared.as_bytes();
            let mut probes = Probes::default();
            let pairs = [
                (&seq[..149], &seq[100..251]),
                (&seq[..k], &[b'N'; 60][..]),
                (&seq[..k - 1], &seq[..k + 3]),
                (&seq[..257], &seq[..k]),
                (&seq[..k], &seq[..k]),
            ];
            let mut ranges = pairs.map(|(a, b)| probes.add_pair(mapped, a, b));
            assert_eq!(
                ranges.each_ref().map(Option::is_some),
                [true, false, true, false, true]
            );
            probes.probe_batch(mapped, ranges.iter_mut().flatten());
            for ((a, b), range) in pairs.into_iter().zip(ranges) {
                let mut expected = HitCollector::new(5);
                let mut actual = HitCollector::new(5);
                for c in [&mut expected, &mut actual] {
                    c.minimum_span = k + 7;
                    c.begin();
                }
                collect_fragment_hits(&owned, &[], a, Some(b), 4, &mut expected);
                if let Some(r) = range {
                    probes.collect(mapped, r, &mut actual);
                } else {
                    collect_fragment_hits(&loaded, &[], a, Some(b), 4, &mut actual);
                }
                assert_eq!(actual.hits, expected.hits);
                assert_eq!(actual.first, expected.first);
                assert_eq!(actual.last, expected.last);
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
    fn packed_width_accounts_for_flag_and_list_offsets() {
        assert_eq!(record_width(17, 7006, 1476354), 5);
        assert_eq!(record_width(31, 1, 0), 4);
        assert_eq!(record_width(31, 2, 0), 5);
        assert_eq!(record_width(31, 2, 256), 5);
        assert_eq!(record_width(31, 2, 257), 6);
        assert_eq!(record_width(62, 2, 0), 8);
        assert_eq!(record_width(62, 3, 0), 12);
    }

    #[test]
    fn relative_end_255_and_absolute_end_256() {
        // These distinct canonical keys all land in the first directory line.
        let (root, dict) = fixture("dense");
        let refs = root.join("refs");
        let keys: Vec<_> = (0u64..)
            .filter(|&key| key % 4 != 3 && permute(key, 16) >> 27 < GROUP as u64)
            .take(256)
            .collect();
        for n in [255, 256] {
            let mut dna = Vec::new();
            for &key in &keys[..n] {
                for i in (0..16).rev() {
                    dna.push(b"ACGT"[((key >> (2 * i)) & 3) as usize]);
                }
                dna.push(b'N');
            }
            fs::write(
                refs.join("one.fa"),
                format!(">one\n{}\n", String::from_utf8(dna).unwrap()),
            )
            .unwrap();
            let (paths, names) = reference_files(&refs).unwrap();
            let index = build(&dict, 16, &paths, names).unwrap();
            let KmerStore::Mapped(m) = &index.store else {
                panic!()
            };
            assert_eq!(m.wide, n == 256);
            assert_eq!(index.len(), n);
            let mut c = HitCollector::new(1);
            for (i, &key) in keys.iter().enumerate() {
                c.begin();
                index.collect_short(key, &mut c);
                assert_eq!(c.hits.len(), usize::from(i < n));
            }
            // Exercise the last bucket and the partial final directory line.
            let pos = m.signature_pos(u32::MAX as u64);
            assert_eq!(m.bounds(pos), (n, n));
        }
        fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn collision_never_bypasses_exact_suffix_check() {
        let (root, dict) = fixture("collision");
        let refs = root.join("refs");
        // Include both a packed record and a 12-byte shared-hit record.
        for n in 1..=3 {
            fs::write(
                refs.join(format!("{n}.fa")),
                format!(">ref\n{}\n", "A".repeat(32)),
            )
            .unwrap();
            let (paths, names) = reference_files(&refs).unwrap();
            let index = build(&dict, 32, &paths, names).unwrap();
            let KmerStore::Mapped(m) = &index.store else {
                panic!()
            };
            let mut c = HitCollector::new(n);
            let collision = 1u64 << 32;
            assert_eq!(signature(0), signature(collision));
            let bounds = m.candidate(collision).unwrap();
            assert_eq!(bounds, (0, 1));
            c.begin();
            m.collect_bucket(collision, bounds, &mut c);
            assert!(c.hits.is_empty());
            m.collect_bucket(0, bounds, &mut c);
            assert_eq!(c.hits, (0..n as u32).collect::<Vec<_>>());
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
