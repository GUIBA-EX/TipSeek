//! 原版 GeneMiner2 reference assembler 的单线程兼容实现。
//!
//! 这不是 UCE assembler 的回退，也不使用 backbone、救援或并行搜索。
//! 目标是保留上游 Python `main_assembler.py` 的参考辅助 DBG 行为，同时把
//! 热路径中的 DNA 编码、文件读取和容器操作换成 Rust。

mod profile;
use ahash::{AHashMap, AHashSet};
use profile::Stage;
use std::collections::{BTreeMap, HashMap};
use std::env;
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Read, Seek, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;
use tipseek_read_store::{Columns, Keep, Store, FILE_NAME, KEEP_FILE};

#[derive(Debug, Clone)]
struct Args {
    reference: PathBuf,
    output: PathBuf,
    ka: usize,
    k_min: usize,
    k_max: usize,
    limit: u32,
    iteration: usize,
    cov_min: f64,
    soft_boundary: isize,
    _processes: usize,
    trace_dir: Option<PathBuf>,
    reference_cache_dir: Option<PathBuf>,
    exhaust_seeds: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct RefInfo {
    depth: u32,
    position: u16,
    reverse: bool,
}

#[derive(Debug, Clone)]
struct KmerInfo<Rank = u32> {
    depth: u32,
    position: u16,
    reverse: bool,
    ref_depth: u32,
    insertion_order: Rank,
    incoming: u8,
}

impl<Rank> KmerInfo<Rank> {
    fn new(insertion_order: Rank) -> Self {
        Self {
            depth: 0,
            position: 1023,
            reverse: true,
            ref_depth: 0,
            insertion_order,
            incoming: 0,
        }
    }
}

#[derive(Debug, Clone)]
struct Walk {
    weights: Vec<u32>,
    bases: Vec<u8>,
}

#[derive(Debug, Clone)]
struct Candidate {
    sequence: String,
    weight: u32,
    support: u32,
}
fn usage(exit_code: i32) -> ! {
    eprintln!(
        "Usage: main_assembler-original-rust -r <ref> -o <out> [options]\n  --assembler-reference-cache-dir <dir>  versioned reference k-mer cache"
    );
    std::process::exit(exit_code);
}

fn next_value(iter: &mut impl Iterator<Item = String>, flag: &str) -> String {
    iter.next().unwrap_or_else(|| {
        eprintln!("Missing value for {flag}");
        usage(2);
    })
}

fn parse_args() -> Args {
    let mut reference = None;
    let mut output = None;
    let mut ka = 39;
    let mut k_min = 21;
    let mut k_max = 39;
    let mut limit = 2;
    let mut iteration = 8192;
    let mut cov_min = 0.0;
    let mut soft_boundary = 0;
    let mut trace_dir = None;
    let mut reference_cache_dir = None;
    let mut processes = 1;
    let mut exhaust_seeds = false;
    let mut it = env::args().skip(1);
    while let Some(flag) = it.next() {
        let value = |it: &mut std::iter::Skip<std::env::Args>, flag: &str| next_value(it, flag);
        match flag.as_str() {
            "-h" | "--help" => usage(0),
            "--exhaust-seeds" => exhaust_seeds = true,
            "-r" => reference = Some(PathBuf::from(value(&mut it, "-r"))),
            "-o" => output = Some(PathBuf::from(value(&mut it, "-o"))),
            "-ka" => ka = value(&mut it, "-ka").parse().unwrap_or_else(|_| usage(2)),
            "-k_min" => {
                k_min = value(&mut it, "-k_min")
                    .parse()
                    .unwrap_or_else(|_| usage(2))
            }
            "-k_max" => {
                k_max = value(&mut it, "-k_max")
                    .parse()
                    .unwrap_or_else(|_| usage(2))
            }
            "-limit_count" => {
                limit = value(&mut it, "-limit_count")
                    .parse()
                    .unwrap_or_else(|_| usage(2))
            }
            "-iteration" => {
                iteration = value(&mut it, "-iteration")
                    .parse()
                    .unwrap_or_else(|_| usage(2))
            }
            "--trace-dir" => trace_dir = Some(PathBuf::from(value(&mut it, "--trace-dir"))),
            "--assembler-reference-cache-dir" => {
                reference_cache_dir = Some(PathBuf::from(value(
                    &mut it,
                    "--assembler-reference-cache-dir",
                )))
            }
            "-cov_min" => {
                cov_min = value(&mut it, "-cov_min")
                    .parse()
                    .unwrap_or_else(|_| usage(2))
            }
            "-sb" | "--soft_boundary" => {
                soft_boundary = value(&mut it, &flag).parse().unwrap_or_else(|_| usage(2))
            }
            "-p" | "--processes" => {
                processes = value(&mut it, &flag).parse().unwrap_or_else(|_| usage(2))
            }
            _ => {
                eprintln!("Unknown option: {flag}");
                usage(2);
            }
        }
    }
    let reference = reference.unwrap_or_else(|| usage(2));
    let output = output.unwrap_or_else(|| usage(2));
    if ka > 63 || k_min > 63 || k_max > 63 || k_min == 0 || k_max < k_min {
        eprintln!("k-mer sizes must be in 1..=63 and k_max must be >= k_min");
        usage(2);
    }
    Args {
        reference,
        output,
        ka,
        k_min,
        k_max,
        limit,
        iteration,
        cov_min,
        reference_cache_dir,
        exhaust_seeds,
        soft_boundary,
        _processes: processes,
        trace_dir,
    }
}
const fn build_base_codes() -> [i8; 256] {
    let mut table = [-1; 256];
    table[b'A' as usize] = 0;
    table[b'a' as usize] = 0;
    table[b'C' as usize] = 1;
    table[b'c' as usize] = 1;
    table[b'G' as usize] = 2;
    table[b'g' as usize] = 2;
    table[b'T' as usize] = 3;
    table[b't' as usize] = 3;
    table[b'U' as usize] = 3;
    table[b'u' as usize] = 3;
    table
}

const BASE_CODES: [i8; 256] = build_base_codes();

#[inline]
fn base_code(base: u8) -> Option<u128> {
    let code = BASE_CODES[base as usize];
    (code >= 0).then_some(code as u128)
}

#[inline]
fn base_char(code: u128) -> u8 {
    b"ACGT"[code as usize]
}

fn normalize_dna(text: &str) -> Vec<u8> {
    let mut normalized = Vec::with_capacity(text.len());
    for base in text.bytes() {
        if let Some(code) = base_code(base) {
            normalized.push(base_char(code));
        }
    }
    normalized
}

/// 从右往左产出窗口；`min_start=1` 精确保留上游图构建漏掉最左窗口的历史边界。
fn for_each_kmer_rtl(seq: &[u8], k: usize, min_start: usize, mut visit: impl FnMut(u128, usize)) {
    if seq.len() < k || min_start > seq.len() - k {
        return;
    }
    let mut start = seq.len() - k;
    let mut value = encode(&seq[start..start + k]).expect("normalized DNA");
    let high_shift = 2 * (k - 1);
    let mut ordinal = 0usize;
    loop {
        visit(value, ordinal);
        if start == min_start {
            break;
        }
        start -= 1;
        value = (base_code(seq[start]).expect("normalized DNA") << high_shift) | (value >> 2);
        ordinal += 1;
    }
}

/// 直接从正向序列生成 RC 的右到左窗口，省掉 reverse-complement 字符串分配。
fn for_each_rc_kmer_rtl(
    seq: &[u8],
    k: usize,
    min_start: usize,
    mut visit: impl FnMut(u128, usize),
) {
    if seq.len() < k || min_start > seq.len() - k {
        return;
    }
    let last_forward_start = seq.len() - k - min_start;
    let mut value = reverse_kmer(encode(&seq[..k]).expect("normalized DNA"), k);
    for start in 0..=last_forward_start {
        visit(value, start);
        if start < last_forward_start {
            let base = base_code(seq[start + k]).expect("normalized DNA");
            value = (value >> 2) | ((3 - base) << (2 * (k - 1)));
        }
    }
}

fn encode(seq: &[u8]) -> Option<u128> {
    let mut value = 0;
    for &base in seq {
        value = (value << 2) | base_code(base)?;
    }
    Some(value)
}

fn reverse_kmer(value: u128, k: usize) -> u128 {
    // Reverse the order of two-bit bases, then complement both bits.
    const EVEN: u128 = u128::MAX / 3;
    let rev = (!value).reverse_bits();
    (((rev & EVEN) << 1) | ((rev >> 1) & EVEN)) >> (128 - 2 * k)
}

fn reverse_complement(seq: &str) -> String {
    seq.bytes()
        .rev()
        .map(|base| match base_code(base) {
            Some(code) => base_char(3 - code) as char,
            None => 'N',
        })
        .collect()
}

fn decode(mut value: u128, k: usize) -> String {
    let mut out = vec![b'A'; k];
    for pos in (0..k).rev() {
        out[pos] = base_char(value & 3);
        value >>= 2;
    }
    String::from_utf8(out).expect("DNA alphabet is UTF-8")
}

fn read_fasta(path: &Path) -> io::Result<Vec<(String, String)>> {
    let reader = BufReader::with_capacity(1024 * 1024, File::open(path)?);
    let mut records = Vec::new();
    let mut title = String::new();
    let mut sequence = String::new();
    for line in reader.lines() {
        let line = line?;
        if let Some(rest) = line.strip_prefix('>') {
            if !title.is_empty() {
                records.push((std::mem::take(&mut title), std::mem::take(&mut sequence)));
            }
            title = rest.to_owned();
        } else {
            sequence.push_str(&line);
        }
    }
    if !title.is_empty() {
        records.push((title, sequence));
    }
    Ok(records)
}

fn known_read_segments(sequence: &str) -> Vec<String> {
    let mut result = Vec::new();
    let mut segment = String::with_capacity(sequence.len());
    for base in sequence.bytes() {
        if let Some(code) = base_code(base) {
            segment.push(base_char(code) as char);
        } else if !segment.is_empty() {
            result.push(std::mem::take(&mut segment));
        }
    }
    if !segment.is_empty() {
        result.push(segment);
    }
    result
}

fn read_sequences(path: &Path, fasta: bool, preserve_boundaries: bool) -> io::Result<Vec<String>> {
    let raw = if fasta {
        read_fasta(path)?
            .into_iter()
            .map(|(_, s)| s)
            .collect::<Vec<_>>()
    } else {
        let reader = BufReader::with_capacity(1024 * 1024, File::open(path)?);
        let mut lines = reader.lines();
        let mut sequences = Vec::new();
        while let Some(header) = lines.next() {
            let _ = header?;
            let sequence = lines
                .next()
                .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "truncated FASTQ"))??;
            let _plus = lines
                .next()
                .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "truncated FASTQ"))??;
            let _quality = lines
                .next()
                .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "truncated FASTQ"))??;
            sequences.push(sequence);
        }
        sequences
    };
    normalize_reads(raw, preserve_boundaries)
}

fn normalize_reads(raw: Vec<String>, preserve_boundaries: bool) -> io::Result<Vec<String>> {
    if !preserve_boundaries {
        return Ok(raw
            .into_iter()
            .map(|s| String::from_utf8(normalize_dna(&s)).unwrap())
            .collect());
    }
    // Never manufacture an edge across an unknown read base. In exon mode
    // each known block is a path; no sequence from opposite sides is joined.
    let first_split = raw
        .first()
        .is_some_and(|s| s.bytes().any(|b| base_code(b).is_none()));
    let mut known = Vec::with_capacity(raw.len());
    for sequence in raw {
        // Almost all cleaned reads already contain uppercase A/C/G/T. Keep
        // their allocation instead of copying and growing another string.
        if sequence
            .bytes()
            .all(|b| matches!(b, b'A' | b'C' | b'G' | b'T'))
        {
            if !sequence.is_empty() {
                known.push(sequence);
            }
        } else {
            known.extend(known_read_segments(&sequence));
        }
    }
    if first_split {
        // A tiny first block cannot set the representative read slice length.
        if let Some((largest, _)) = known.iter().enumerate().max_by_key(|(_, s)| s.len()) {
            known.swap(0, largest);
        }
    }
    Ok(known)
}
fn fasta_files(reference: &Path) -> io::Result<Vec<(String, PathBuf)>> {
    let mut paths = Vec::new();
    if reference.is_file() {
        paths.push(reference.to_path_buf());
    } else if reference.is_dir() {
        for entry in fs::read_dir(reference)? {
            let path = entry?.path();
            if path.is_file() {
                paths.push(path);
            }
        }
    }
    paths.sort();
    Ok(paths
        .into_iter()
        .filter_map(|path| {
            let ext = path.extension()?.to_str()?.to_ascii_lowercase();
            if ["fa", "fas", "fasta"].contains(&ext.as_str()) {
                Some((path.file_stem()?.to_str()?.to_owned(), path))
            } else {
                None
            }
        })
        .collect())
}

// Both cached and streaming paths visit records and strands in the same order.
struct Reference<'a> {
    path: &'a Path,
    normalized: Option<Vec<Vec<u8>>>,
}

impl<'a> Reference<'a> {
    fn new(path: &'a Path) -> Self {
        Self {
            path,
            normalized: None,
        }
    }

    fn sequences(&mut self) -> io::Result<&[Vec<u8>]> {
        if self.normalized.is_none() {
            self.normalized = Some(
                read_fasta(self.path)?
                    .into_iter()
                    .map(|(_, raw)| normalize_dna(&raw))
                    .collect(),
            );
        }
        Ok(self.normalized.as_deref().unwrap())
    }
}

fn visit_reference(
    reference: &mut Reference<'_>,
    k: usize,
    mut visit: impl FnMut(u128, u16, bool),
) -> io::Result<u32> {
    let records = reference.sequences()?;
    let ref_count = records.len() as u32;
    for seq in records {
        if seq.len() < k {
            continue;
        }
        let count = seq.len() - k + 1;
        let mut add =
            |key, j: usize, reverse| visit(key, (((j + 1) * 1000) / count) as u16, reverse);
        // Forward first: the first encounter determines position and strand.
        for_each_kmer_rtl(seq, k, 0, |key, j| add(key, j, false));
        for_each_rc_kmer_rtl(seq, k, 0, |key, j| add(key, j, true));
    }
    Ok(ref_count)
}

fn build_ref_dict(path: &Path, k: usize) -> io::Result<(HashMap<u128, RefInfo>, u32)> {
    let mut dict = HashMap::new();
    let ref_count = visit_reference(&mut Reference::new(path), k, |key, position, reverse| {
        dict.entry(key)
            .or_insert(RefInfo {
                depth: 0,
                position,
                reverse,
            })
            .depth += 1;
    })?;
    Ok((dict, ref_count))
}

const REF_CACHE_MAGIC: &[u8; 8] = b"GM2ORC01";
const REF_CACHE_FORMAT: u32 = 1;
const REF_CACHE_IMPLEMENTATION: u32 = 1;

#[derive(Debug, Clone)]
struct RefCacheHeader {
    format_version: u32,
    implementation_version: u32,
    k: u32,
    reference_path: String,
    reference_size: u64,
    reference_mtime_ns: u128,
    reference_count: u32,
    entry_count: u64,
}

fn read_u32(reader: &mut impl Read) -> io::Result<u32> {
    let mut b = [0; 4];
    reader.read_exact(&mut b)?;
    Ok(u32::from_le_bytes(b))
}
fn read_u64(reader: &mut impl Read) -> io::Result<u64> {
    let mut b = [0; 8];
    reader.read_exact(&mut b)?;
    Ok(u64::from_le_bytes(b))
}
fn read_u128(reader: &mut impl Read) -> io::Result<u128> {
    let mut b = [0; 16];
    reader.read_exact(&mut b)?;
    Ok(u128::from_le_bytes(b))
}

fn reference_identity(path: &Path) -> io::Result<(String, u64, u128)> {
    let canonical = path.canonicalize().unwrap_or_else(|_| path.to_path_buf());
    let metadata = fs::metadata(path)?;
    let modified_ns = metadata
        .modified()
        .ok()
        .and_then(|t| t.duration_since(std::time::UNIX_EPOCH).ok())
        .map(|t| t.as_nanos())
        .unwrap_or(0);
    Ok((
        canonical.to_string_lossy().into_owned(),
        metadata.len(),
        modified_ns,
    ))
}

fn reference_cache_key(path: &Path, k: usize) -> io::Result<String> {
    let (canonical, size, modified) = reference_identity(path)?;
    let mut hash = 14695981039346656037u64;
    for byte in canonical
        .as_bytes()
        .iter()
        .chain(size.to_le_bytes().iter())
        .chain(modified.to_le_bytes().iter())
        .chain((k as u64).to_le_bytes().iter())
    {
        hash ^= *byte as u64;
        hash = hash.wrapping_mul(1099511628211);
    }
    Ok(format!(
        "ref-v{}-k{}-{hash:016x}.gm2orc",
        REF_CACHE_FORMAT, k
    ))
}

fn write_ref_cache_header(writer: &mut impl Write, h: &RefCacheHeader) -> io::Result<()> {
    writer.write_all(REF_CACHE_MAGIC)?;
    writer.write_all(&h.format_version.to_le_bytes())?;
    writer.write_all(&h.implementation_version.to_le_bytes())?;
    writer.write_all(&h.k.to_le_bytes())?;
    writer.write_all(&(h.reference_path.len() as u32).to_le_bytes())?;
    writer.write_all(h.reference_path.as_bytes())?;
    writer.write_all(&h.reference_size.to_le_bytes())?;
    writer.write_all(&h.reference_mtime_ns.to_le_bytes())?;
    writer.write_all(&h.reference_count.to_le_bytes())?;
    writer.write_all(&h.entry_count.to_le_bytes())
}

fn read_ref_cache_header(reader: &mut impl Read) -> io::Result<RefCacheHeader> {
    let mut magic = [0; 8];
    reader.read_exact(&mut magic)?;
    if &magic != REF_CACHE_MAGIC {
        return Err(io::Error::new(io::ErrorKind::InvalidData, "cache magic"));
    }
    let format_version = read_u32(reader)?;
    let implementation_version = read_u32(reader)?;
    let k = read_u32(reader)?;
    let path_len = read_u32(reader)? as usize;
    if path_len > 1_048_576 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "cache path length",
        ));
    }
    let mut path = vec![0; path_len];
    reader.read_exact(&mut path)?;
    Ok(RefCacheHeader {
        format_version,
        implementation_version,
        k,
        reference_path: String::from_utf8(path)
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "cache path"))?,
        reference_size: read_u64(reader)?,
        reference_mtime_ns: read_u128(reader)?,
        reference_count: read_u32(reader)?,
        entry_count: read_u64(reader)?,
    })
}

fn write_ref_cache_entry(writer: &mut impl Write, key: u128, info: RefInfo) -> io::Result<()> {
    writer.write_all(&key.to_le_bytes())?;
    writer.write_all(&info.depth.to_le_bytes())?;
    writer.write_all(&info.position.to_le_bytes())?;
    writer.write_all(&[u8::from(info.reverse)])
}
fn read_ref_cache_entry(reader: &mut impl Read) -> io::Result<(u128, RefInfo)> {
    let key = read_u128(reader)?;
    let depth = read_u32(reader)?;
    let mut p = [0; 2];
    reader.read_exact(&mut p)?;
    let mut s = [0; 1];
    reader.read_exact(&mut s)?;
    if s[0] > 1 {
        return Err(io::Error::new(io::ErrorKind::InvalidData, "cache strand"));
    }
    Ok((
        key,
        RefInfo {
            depth,
            position: u16::from_le_bytes(p),
            reverse: s[0] == 1,
        },
    ))
}

fn load_ref_cache(
    cache_path: &Path,
    reference_path: &Path,
    k: usize,
) -> io::Result<Option<(HashMap<u128, RefInfo>, u32)>> {
    let file = match File::open(cache_path) {
        Ok(file) => file,
        Err(error) if error.kind() == io::ErrorKind::NotFound => return Ok(None),
        Err(error) => return Err(error),
    };
    let file_size = file.metadata()?.len();
    let mut reader = BufReader::new(file);
    let header = read_ref_cache_header(&mut reader)?;
    let (path, size, modified_ns) = reference_identity(reference_path)?;
    if header.format_version != REF_CACHE_FORMAT
        || header.implementation_version != REF_CACHE_IMPLEMENTATION
        || header.k != k as u32
        || header.reference_path != path
        || header.reference_size != size
        || header.reference_mtime_ns != modified_ns
        || header.entry_count > usize::MAX as u64
    {
        return Ok(None);
    }
    const ENTRY_BYTES: u64 = 16 + 4 + 2 + 1;
    let header_bytes = reader.stream_position()?;
    let expected_size = header
        .entry_count
        .checked_mul(ENTRY_BYTES)
        .and_then(|bytes| header_bytes.checked_add(bytes))
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "cache size overflow"))?;
    if expected_size != file_size {
        return Err(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            "cache size mismatch",
        ));
    }
    let mut dictionary = HashMap::with_capacity(header.entry_count as usize);
    for _ in 0..header.entry_count {
        let (key, info) = read_ref_cache_entry(&mut reader)?;
        if dictionary.insert(key, info).is_some() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "duplicate cache k-mer",
            ));
        }
    }
    Ok(Some((dictionary, header.reference_count)))
}

fn write_ref_cache(
    cache_path: &Path,
    reference_path: &Path,
    k: usize,
    dictionary: &HashMap<u128, RefInfo>,
    reference_count: u32,
) -> io::Result<()> {
    let (path, size, modified_ns) = reference_identity(reference_path)?;
    let header = RefCacheHeader {
        format_version: REF_CACHE_FORMAT,
        implementation_version: REF_CACHE_IMPLEMENTATION,
        k: k as u32,
        reference_path: path,
        reference_size: size,
        reference_mtime_ns: modified_ns,
        reference_count,
        entry_count: dictionary.len() as u64,
    };
    let temporary = cache_path.with_extension(format!("gm2orc.{}.tmp", std::process::id()));
    let result = (|| -> io::Result<()> {
        let mut writer = BufWriter::new(File::create(&temporary)?);
        write_ref_cache_header(&mut writer, &header)?;
        let mut entries: Vec<_> = dictionary.iter().map(|(&key, &info)| (key, info)).collect();
        entries.sort_unstable_by_key(|entry| entry.0);
        for (key, info) in entries {
            write_ref_cache_entry(&mut writer, key, info)?;
        }
        writer.flush()?;
        writer.get_ref().sync_all()?;
        drop(writer);
        fs::rename(&temporary, cache_path)?;
        Ok(())
    })();
    if result.is_err() {
        let _ = fs::remove_file(&temporary);
    }
    result
}
fn make_ref_dict(
    path: &Path,
    k: usize,
    cache_dir: Option<&Path>,
) -> io::Result<(HashMap<u128, RefInfo>, u32)> {
    let Some(cache_dir) = cache_dir else {
        return build_ref_dict(path, k);
    };
    if fs::create_dir_all(cache_dir).is_err() {
        return build_ref_dict(path, k);
    }
    let cache_path = cache_dir.join(reference_cache_key(path, k)?);
    match load_ref_cache(&cache_path, path, k) {
        Ok(Some(cached)) => return Ok(cached),
        Ok(None) => {}
        Err(_) => {
            let _ = fs::remove_file(&cache_path);
        }
    }
    let built = build_ref_dict(path, k)?;
    let _ = write_ref_cache(&cache_path, path, k, &built.0, built.1);
    Ok(built)
}
fn make_reads_dict(reads: &[String]) -> (AHashMap<String, u32>, usize) {
    let mut slices = AHashMap::new();
    let read_len = reads
        .iter()
        .find(|read| !read.is_empty())
        .map_or(0, |read| read.len());
    let slice_len = read_len * 9 / 10;
    if slice_len == 0 {
        return (slices, 0);
    }
    for read in reads {
        if read.len() < slice_len {
            continue;
        }
        let start = (read.len() - slice_len) / 2;
        let end = read.len() - start;
        *slices
            .entry(read[start..start + slice_len].to_owned())
            .or_insert(0) += 1;
        // For an odd overhang the opposite strand starts one base later.
        *slices
            .entry(reverse_complement(&read[end - slice_len..end]))
            .or_insert(0) += 1;
    }
    (slices, slice_len)
}
trait GraphKey:
    Copy
    + Ord
    + std::hash::Hash
    + Into<u128>
    + std::ops::Shl<usize, Output = Self>
    + std::ops::Shr<usize, Output = Self>
    + std::ops::BitAnd<Output = Self>
    + std::ops::BitOr<Output = Self>
{
    fn from_kmer(key: u128) -> Self;
}

impl GraphKey for u64 {
    fn from_kmer(key: u128) -> Self {
        debug_assert!(key <= u64::MAX as u128);
        key as u64
    }
}

impl GraphKey for u128 {
    fn from_kmer(key: u128) -> Self {
        key
    }
}

type Graph<K, Rank = u32> = AHashMap<K, KmerInfo<Rank>>;

// Keep the predecessor separate so even k=32 rolls in a u64.
fn visit_edges<K: GraphKey>(seq: &[u8], k: usize, mut visit: impl FnMut(K, u8)) {
    if seq.len() <= k {
        return;
    }
    let high = 2 * (k - 1);
    let mask = K::from_kmer((1u128 << (2 * k)) - 1);
    let start = encode(&seq[..k]).expect("normalized DNA");
    let mut forward = K::from_kmer(start);
    let mut reverse = K::from_kmer(reverse_kmer(start, k));
    for &base in &seq[k..] {
        let next = base_code(base).expect("normalized DNA");
        let rc_predecessor = 3 - next;
        visit(reverse, rc_predecessor as u8);
        reverse = (reverse >> 2) | (K::from_kmer(rc_predecessor) << high);
        let predecessor = (forward >> high).into() as u8;
        forward = ((forward << 2) & mask) | K::from_kmer(next);
        visit(forward, predecessor);
    }
}

// The number of directed edge observations bounds the number of distinct
// nodes. Saturation must select the wide path even on 32-bit targets.
fn compact_capacity(read_count: usize, edges: usize) -> Option<usize> {
    let limit = u32::MAX as usize;
    (read_count < limit && edges < limit).then_some(edges / 4)
}

fn compact_graph<K: GraphKey>(reads: &[String], k: usize) -> Option<Graph<K>> {
    let estimated = reads
        .iter()
        .fold(0usize, |total, read| {
            total.saturating_add(read.len().saturating_sub(k))
        })
        .saturating_mul(2);
    let mut graph = Graph::<K>::with_capacity(compact_capacity(reads.len(), estimated)?);
    for (id, read) in reads.iter().enumerate() {
        // compact_capacity checked the read count. Zero denotes an unseen read.
        let stamp = (id + 1) as u32;
        visit_edges::<K>(read.as_bytes(), k, |key, predecessor| {
            // The original rank orders nodes by first read, then numeric key.
            // Only seeds need that order unless exact trace ranks are requested.
            let node = graph.entry(key).or_insert_with(|| KmerInfo::new(stamp));
            // Reference projection starts only after graph construction. Use
            // that slot for the last read that contributed depth, not a flag
            // per edge: both orientations of a read share the same stamp.
            if node.ref_depth != stamp {
                node.ref_depth = stamp;
                node.depth += 1;
            }
            node.incoming |= 1 << predecessor;
        });
    }
    for node in graph.values_mut() {
        node.ref_depth = 0;
    }
    Some(graph)
}

// seeds.tsv exposes dense insertion ranks from before the depth filter.
fn materialize_ranks<K: GraphKey>(graph: &mut Graph<K>) {
    let mut nodes: Vec<_> = graph.iter_mut().collect();
    nodes.sort_unstable_by_key(|(key, info)| (info.insertion_order, **key));
    for (rank, (_, info)) in nodes.into_iter().enumerate() {
        info.insertion_order = rank as u32;
    }
}

// Very large loci retain the original sorted-edge algorithm and usize ranks.
// Grow on demand: reserving a fraction of a saturated bound can itself overflow.
fn wide_graph<K: GraphKey>(reads: &[String], k: usize) -> io::Result<Graph<K, usize>> {
    let mut graph = Graph::<K, usize>::new();
    let mut edges = Vec::new();
    for read in reads {
        edges.clear();
        visit_edges::<K>(read.as_bytes(), k, |key, predecessor| {
            edges.push((key.into() << 2) | u128::from(predecessor));
        });
        edges.sort_unstable();
        for group in edges.chunk_by(|a, b| a >> 2 == b >> 2) {
            let order = graph.len();
            let node = graph
                .entry(K::from_kmer(group[0] >> 2))
                .or_insert_with(|| KmerInfo::new(order));
            node.depth = node
                .depth
                .checked_add(1)
                .ok_or_else(|| io::Error::other("k-mer depth exceeds u32 capacity"))?;
            for edge in group {
                node.incoming |= 1 << (edge & 3);
            }
        }
    }
    Ok(graph)
}

/// 按上游 `Calculate_Kmer_Size` 的统计规则选自动 k；输入正是 reads_dict 的键。
fn calculate_kmer_size(
    reference: &mut Reference<'_>,
    reads: &AHashMap<String, u32>,
    slice_len: usize,
    mut k_min: usize,
    k_max: usize,
    error_limit: u32,
) -> io::Result<usize> {
    if slice_len <= k_min {
        return Ok(k_min);
    }
    if k_min.is_multiple_of(2) {
        k_min += 1;
    }
    if k_min > k_max {
        return Ok(k_min);
    }
    if k_min <= 32 {
        select_k::<u64>(
            reference.sequences()?,
            reads,
            slice_len,
            k_min,
            k_max,
            error_limit,
        )
    } else {
        select_k::<u128>(
            reference.sequences()?,
            reads,
            slice_len,
            k_min,
            k_max,
            error_limit,
        )
    }
}

// Visit in reference coordinates from right to left, keeping the same run
// boundaries as the original forward-strand scan.
fn canonical_windows<K: GraphKey>(seq: &[u8], k: usize, mut visit: impl FnMut(K)) {
    if seq.len() < k {
        return;
    }
    let start = seq.len() - k;
    let first = encode(&seq[start..]).expect("normalized DNA");
    let mut forward = K::from_kmer(first);
    let mut reverse = K::from_kmer(reverse_kmer(first, k));
    let mask = K::from_kmer((1u128 << (2 * k)) - 1);
    visit(forward.min(reverse));
    for &b in seq[..start].iter().rev() {
        let base = base_code(b).expect("normalized DNA");
        forward = (forward >> 2) | (K::from_kmer(base) << (2 * k - 2));
        reverse = ((reverse << 2) & mask) | K::from_kmer(3 - base);
        visit(forward.min(reverse));
    }
}

fn select_k<K: GraphKey>(
    sequences: &[Vec<u8>],
    reads: &AHashMap<String, u32>,
    slice_len: usize,
    k_min: usize,
    k_max: usize,
    error_limit: u32,
) -> io::Result<usize> {
    // Odd k precludes reverse-complement palindromes. Each physical window
    // contributed once to each of two distinct strand counts in the old table.
    debug_assert!(k_min % 2 == 1);
    // Index the reference only if its extra pass spans less than half the
    // read windows. Both paths use the same saturating count per window.
    let ref_windows: usize = sequences
        .iter()
        .map(|s| s.len().saturating_sub(k_min - 1))
        .sum();
    let read_windows = reads.len().saturating_mul(slice_len - k_min + 1);
    let mut observed = AHashMap::<K, u32>::new();
    if ref_windows < read_windows / 2 {
        observed.reserve(ref_windows.min(reads.len().saturating_mul(16)));
        for seq in sequences {
            canonical_windows::<K>(seq, k_min, |key| {
                observed.entry(key).or_default();
            });
        }
        for read in reads.keys() {
            canonical_windows::<K>(read.as_bytes(), k_min, |key| {
                if let Some(n) = observed.get_mut(&key).filter(|n| **n <= error_limit) {
                    *n = n.saturating_add(1);
                }
            });
        }
    } else {
        observed.reserve(reads.len().saturating_mul(16));
        for read in reads.keys() {
            canonical_windows::<K>(read.as_bytes(), k_min, |key| {
                let n = observed.entry(key).or_default();
                if *n <= error_limit {
                    *n = n.saturating_add(1);
                }
            });
        }
    }
    let width = k_max - k_min + 1;
    let mut run_stats = vec![0u32; width];
    for sequence in sequences {
        if sequence.len() < k_min {
            continue;
        }
        let mut runs = vec![0usize];
        canonical_windows::<K>(sequence, k_min, |key| {
            if observed.get(&key).is_some_and(|&n| n > error_limit) {
                let last = runs.last_mut().expect("initial run");
                *last += 1;
                if *last >= width {
                    runs.push(width / 2);
                }
            } else if *runs.last().expect("initial run") != 0 {
                runs.push(0);
            }
        });
        for run in runs {
            if run == 0 {
                continue;
            }
            let mut offset = run - 1;
            offset -= offset % 2;
            if offset < width {
                run_stats[offset] += 1;
            }
            for step in (2..=offset).step_by(2) {
                run_stats[offset - step] += 1;
            }
        }
    }
    let Some(upper_offset) = run_stats.iter().rposition(|&n| n > 0) else {
        return Ok(k_min);
    };
    let upper = k_min + upper_offset;
    let lower = upper.div_ceil(2);
    let scores: Vec<(usize, f64)> = run_stats
        .iter()
        .enumerate()
        .filter_map(|(offset, &count)| {
            let k = k_min + offset;
            (lower < k && k <= upper)
                .then_some((k, count as f64 * k as f64 / (slice_len - k + 1) as f64))
        })
        .collect();
    let cutoff = scores.iter().map(|(_, score)| *score).fold(0.0, f64::max) / 2.0;
    Ok(scores
        .iter()
        .rev()
        .find(|(_, score)| *score > cutoff)
        .map(|(k, _)| *k)
        .unwrap_or(k_min))
}

fn sorted_median(sorted: &[u32]) -> Option<f64> {
    if sorted.is_empty() {
        return None;
    }
    let n = sorted.len();
    Some(if n % 2 == 1 {
        sorted[n / 2] as f64
    } else {
        (sorted[n / 2 - 1] + sorted[n / 2]) as f64 / 2.0
    })
}

fn quartile(mut sorted: Vec<u32>) -> Option<(f64, f64, f64, u32)> {
    if sorted.is_empty() {
        return None;
    }
    sorted.sort_unstable();
    let n = sorted.len();
    let mid = n / 2;
    let (left, right) = if n % 2 == 1 {
        (&sorted[..mid], &sorted[mid + 1..])
    } else {
        (&sorted[..mid], &sorted[mid..])
    };
    Some((
        sorted_median(left).unwrap_or(sorted[0] as f64),
        sorted_median(&sorted).unwrap(),
        sorted_median(right).unwrap_or(*sorted.last().unwrap() as f64),
        sorted[n - 1] + 1,
    ))
}

fn walk_graph<K: GraphKey, Rank>(
    graph: &Graph<K, Rank>,
    seed: u128,
    k: usize,
    mut iteration: usize,
) -> (Vec<Walk>, AHashSet<u128>, Vec<u16>, u32) {
    let suffix_mask = (1u128 << (2 * k - 2)) - 1;
    let mut path = vec![seed];
    let mut seen: HashMap<u128, u32> = HashMap::from([(seed, 1)]);
    type WeightedNode = (u128, u16, u32);
    type WalkStackEntry = (Vec<WeightedNode>, usize, u16);
    let mut stack: Vec<WalkStackEntry> = Vec::new();
    let mut weights = Vec::new();
    let mut bases = Vec::new();
    let mut walks = Vec::new();
    let mut positions = Vec::new();
    let mut position = 0u16;
    let mut distance = 0usize;
    let mut best = 0u32;
    let mut used: AHashSet<u128> = AHashSet::from_iter([seed]);
    while iteration > 0 {
        let next_start = (path.last().unwrap() & suffix_mask) << 2;
        let mut candidates = [WeightedNode::default(); 4];
        let mut count = 0;
        for base in 0..4u128 {
            let key = next_start + base;
            if let Some(info) = graph.get(&K::from_kmer(key)) {
                if seen.get(&key).copied().unwrap_or(0) == 0 {
                    candidates[count] = (key, info.position, info.depth + info.ref_depth);
                    count += 1;
                }
            }
        }
        // Stable sort preserves ascending base order for ties.
        let mut nodes = &mut candidates[..count];
        nodes.sort_by_key(|node| std::cmp::Reverse(node.2));
        if nodes.is_empty() {
            iteration -= 1;
            let total: u32 = weights.iter().sum();
            walks.push(Walk {
                weights: weights.clone(),
                bases: bases.clone(),
            });
            best = best.max(total);
            for _ in 0..distance {
                if let Some(key) = path.pop() {
                    if let Some(count) = seen.get_mut(&key) {
                        *count -= 1;
                    }
                }
                weights.pop();
                bases.pop();
            }
            let Some((alternatives, saved_distance, saved_position)) = stack.pop() else {
                break;
            };
            nodes = &mut candidates[..alternatives.len()];
            nodes.copy_from_slice(&alternatives);
            distance = saved_distance;
            position = saved_position;
        }
        if nodes.len() >= 2 {
            stack.push((nodes[1..].to_vec(), distance, position));
            distance = 0;
        }
        let (key, next_position, weight) = nodes[0];
        if next_position > 0 {
            position = next_position;
        }
        path.push(key);
        *seen.entry(key).or_insert(0) += 1;
        used.insert(key);
        positions.push(next_position);
        weights.push(weight);
        bases.push((key & 3) as u8);
        distance += 1;
    }
    (walks, used, positions, best)
}

fn process_walks(
    mut walks: Vec<Walk>,
    max_weight: u32,
    slice_len: usize,
    reads: &AHashMap<String, u32>,
    soft: usize,
) -> Vec<Candidate> {
    for walk in &mut walks {
        if walk.weights.len() > 2 {
            let q1 = quartile(walk.weights.clone())
                .map(|q| q.0 as u32)
                .unwrap_or(0);
            let cut = walk
                .weights
                .iter()
                .rposition(|&value| value >= q1)
                .unwrap_or(usize::MAX);
            if cut != usize::MAX && cut + soft + 1 < walk.weights.len() {
                walk.weights.truncate(cut + soft + 1);
                walk.bases.truncate(cut + soft + 1);
            }
        }
    }
    let mut out: Vec<Candidate> = walks
        .into_iter()
        .filter_map(|walk| {
            let weight: u32 = walk.weights.iter().sum();
            if weight <= max_weight / 2 {
                return None;
            }
            let sequence = String::from_utf8(
                walk.bases
                    .into_iter()
                    .map(|code| base_char(code as u128))
                    .collect(),
            )
            .unwrap();
            let support = slice_support(&sequence, slice_len, reads);
            Some(Candidate {
                sequence,
                weight,
                support,
            })
        })
        .collect();
    out.sort_by_key(|candidate| std::cmp::Reverse(candidate.support));
    out
}

fn slice_support(sequence: &str, slice_len: usize, reads: &AHashMap<String, u32>) -> u32 {
    support_span(sequence, slice_len, reads).0
}

// Preserve the upstream omission of start zero. Use full slice equality for
// both support and coverage, including after hash collisions.
fn support_span(sequence: &str, slice_len: usize, reads: &AHashMap<String, u32>) -> (u32, usize) {
    if slice_len == 0 || sequence.len() <= slice_len {
        return (0, 0);
    }
    let _timer = profile::start(Stage::Support);
    let mut total = 0;
    let mut left = sequence.len();
    let mut right = 0usize;
    for start in (1..=sequence.len() - slice_len).rev() {
        if let Some(count) = reads.get(&sequence[start..start + slice_len]) {
            total += count;
            left = start;
            right = right.max(start + slice_len);
        }
    }
    (total, right.saturating_sub(left))
}

struct ContigSearch<'a, K, Rank> {
    reads: &'a AHashMap<String, u32>,
    slice_len: usize,
    graph: &'a Graph<K, Rank>,
    seed: u128,
    k: usize,
    cov_min: f64,
    iteration: usize,
    soft: usize,
}

// Unanchored recovery emits only unambiguous graph paths. It must not spend
// thousands of branch combinations inventing repeat traversals without a reference
// anchor. Branch boundaries remain separate candidates for annotation/read audit.
fn get_unanchored_contig<K: GraphKey, Rank>(
    search: ContigSearch<'_, K, Rank>,
    require_observed: bool,
    mut used: AHashSet<u128>,
) -> (Vec<Candidate>, AHashSet<u128>, i32) {
    let ContigSearch {
        reads,
        slice_len,
        graph,
        seed,
        k,
        ..
    } = search;
    let mask = (1u128 << (2 * k - 2)) - 1;
    used.clear();
    used.insert(seed);
    used.insert(reverse_kmer(seed, k));
    let mut extend = |start: u128| {
        let mut current = start;
        let mut reverse = reverse_kmer(start, k);
        let mut bases = String::new();
        let mut weight = 0;
        loop {
            let prefix = (current & mask) << 2;
            // Each observed edge also entered the reverse graph. Its incoming
            // bits, complemented, are the outgoing bases on this strand. If
            // filtering removed the reverse node, check all four as before.
            let mut outgoing = if require_observed {
                graph
                    .get(&K::from_kmer(reverse))
                    .map_or(15, |rc| rc.incoming.reverse_bits() >> 4)
            } else {
                15
            };
            let pred_bit = 1 << (current >> (2 * k - 2));
            let mut next = None;
            while outgoing != 0 {
                let b = outgoing.trailing_zeros();
                outgoing &= outgoing - 1;
                let node = prefix | u128::from(b);
                if let Some(info) = graph.get(&K::from_kmer(node)) {
                    if require_observed && info.incoming & pred_bit == 0 {
                        continue;
                    }
                    if next.is_some() {
                        next = None;
                        break;
                    }
                    next = Some((node, info));
                }
            }
            let Some((node, info)) = next else { break };
            // The reverse seed may itself be absent after depth filtering.
            // In that case count the surviving predecessors explicitly.
            let incoming = if require_observed && info.incoming == pred_bit && current != start {
                1
            } else {
                (0..4)
                    .filter(|b| !require_observed || info.incoming & (1 << b) != 0)
                    .map(|b| (b << (2 * k - 2)) | (node >> 2))
                    .filter(|&n| graph.contains_key(&K::from_kmer(n)))
                    .take(2)
                    .count()
            };
            // The used set always contains both orientations.
            if incoming != 1 || !used.insert(node) {
                break;
            }
            reverse = (reverse >> 2) | ((3 - (node & 3)) << (2 * k - 2));
            used.insert(reverse);
            bases.push(base_char(node & 3) as char);
            weight += info.depth;
            current = node;
        }
        (bases, weight)
    };
    let (right, right_weight) = extend(seed);
    let (left, left_weight) = extend(reverse_kmer(seed, k));
    let sequence = format!("{}{}{}", reverse_complement(&left), decode(seed, k), right);
    let support = slice_support(&sequence, slice_len, reads);
    let candidate = Candidate {
        sequence,
        support,
        weight: left_weight + right_weight,
    };
    let position = graph
        .get(&K::from_kmer(seed))
        .filter(|info| info.ref_depth > 0)
        .map_or(-2, |info| i32::from(info.position));
    (vec![candidate], used, position)
}

fn get_contigs<K: GraphKey, Rank>(
    search: ContigSearch<'_, K, Rank>,
) -> (Vec<Candidate>, AHashSet<u128>, i32) {
    let ContigSearch {
        reads,
        slice_len,
        graph,
        seed,
        k,
        cov_min,
        iteration,
        soft,
    } = search;
    let (forward, used_f, pos_f, weight_f) = walk_graph(graph, seed, k, iteration);
    let (reverse, used_r, pos_r, weight_r) = walk_graph(graph, reverse_kmer(seed, k), k, iteration);
    let positions: Vec<u32> = pos_f
        .into_iter()
        .chain(pos_r)
        .filter(|&p| p > 0 && p < 1000)
        .map(u32::from)
        .collect();
    let pos = if positions.len() > 1 {
        quartile(positions).map(|q| q.1 as i32).unwrap_or(-1)
    } else {
        -1
    };
    let mut left = process_walks(reverse, weight_r, slice_len, reads, soft);
    let mut right = process_walks(forward, weight_f, slice_len, reads, soft);
    if left.is_empty() {
        left.push(Candidate {
            sequence: String::new(),
            weight: 0,
            support: 0,
        });
    }
    if right.is_empty() {
        right.push(Candidate {
            sequence: String::new(),
            weight: 0,
            support: 0,
        });
    }
    let seed_seq = decode(seed, k);
    let mut candidates = Vec::new();
    for l in left.iter().take(3) {
        for r in right.iter().take(3) {
            let sequence = format!(
                "{}{}{}",
                reverse_complement(&l.sequence),
                seed_seq,
                r.sequence
            );
            let (support, cov_len) = support_span(&sequence, slice_len, reads);
            let cov_depth = support as f64 * slice_len as f64 / 0.9;
            if cov_min > 0.0
                && (cov_len == 0
                    || cov_depth / (cov_len as f64) < cov_min
                    || cov_depth / (sequence.len() as f64) < cov_min)
            {
                continue;
            }
            candidates.push(Candidate {
                sequence,
                weight: l.weight + r.weight,
                support,
            });
        }
    }
    let mut used = used_f;
    used.extend(used_r);
    (candidates, used, pos)
}

fn write_trace<K: GraphKey, Rank: Copy + Ord + std::fmt::Display>(
    trace_root: &Path,
    key: &str,
    graph: &Graph<K, Rank>,
    seeds: &[(K, u32, u16, u32, Rank)],
) -> io::Result<()> {
    let trace_dir = trace_root.join(key);
    fs::create_dir_all(&trace_dir)?;
    let mut nodes: Vec<_> = graph.iter().collect();
    nodes.sort_by_key(|(_, info)| info.insertion_order);
    let mut graph_out = File::create(trace_dir.join("graph.tsv"))?;
    writeln!(graph_out, "rank\tkmer\tdepth\tposition\treverse\tref_depth")?;
    for (rank, (kmer, info)) in nodes.into_iter().enumerate() {
        writeln!(
            graph_out,
            "{}\t{}\t{}\t{}\t{}\t{}",
            rank,
            (*kmer).into(),
            info.depth,
            info.position,
            u8::from(info.reverse),
            info.ref_depth
        )?;
    }
    let mut seed_out = File::create(trace_dir.join("seeds.tsv"))?;
    writeln!(
        seed_out,
        "seed_rank\tkmer\tdepth\tposition\tref_depth\tgraph_rank"
    )?;
    for (rank, (kmer, depth, position, ref_depth, insertion)) in seeds.iter().enumerate() {
        let kmer: u128 = (*kmer).into();
        writeln!(
            seed_out,
            "{rank}\t{kmer}\t{depth}\t{position}\t{ref_depth}\t{insertion}"
        )?;
    }
    Ok(())
}

fn write_read_trace(trace_root: &Path, key: &str, reads: &[String], k: usize) -> io::Result<()> {
    let trace_dir = trace_root.join(key);
    fs::create_dir_all(&trace_dir)?;
    let mut out = File::create(trace_dir.join("reads.tsv"))?;
    writeln!(out, "read_index\torientation\tsequence\tkmers_sorted")?;
    for (index, read) in reads.iter().take(20).enumerate() {
        for (orientation, sequence) in [
            ("forward", read.clone()),
            ("reverse", reverse_complement(read)),
        ] {
            let bytes = sequence.as_bytes();
            let mut kmers = Vec::new();
            if bytes.len() > k {
                for offset in 0..(bytes.len() - k) {
                    let start = bytes.len() - k - offset;
                    if let Some(kmer) = encode(&bytes[start..start + k]) {
                        kmers.push(kmer);
                    }
                }
            }
            kmers.sort_unstable();
            let text = kmers
                .iter()
                .map(u128::to_string)
                .collect::<Vec<_>>()
                .join(",");
            writeln!(out, "{index}\t{orientation}\t{sequence}\t{text}")?;
        }
    }
    Ok(())
}

fn selected_reads(keep: &Keep, id: usize, preserve_boundaries: bool) -> io::Result<Vec<String>> {
    let mut reads = Vec::new();
    keep.visit(id, |_, _, seq, _| {
        let text = std::str::from_utf8(seq)
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "invalid TSR sequence"))?;
        reads.push(text.to_owned());
        Ok(())
    })?;
    normalize_reads(reads, preserve_boundaries)
}

fn selection(sample: &Path) -> io::Result<Option<Keep>> {
    let filtered = sample.join("filtered");
    let path = filtered.join(KEEP_FILE);
    match path.symlink_metadata() {
        Err(e) if e.kind() == io::ErrorKind::NotFound => return Ok(None),
        Err(e) => return Err(e),
        Ok(_) => (),
    }
    let pe = sample.join("filtered_pe");
    tipseek_read_store::check_directory(&filtered)?;
    if !tipseek_read_store::present(&pe)? {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "reads.keep requires filtered_pe/reads.tsr",
        ));
    }
    tipseek_read_store::check_directory(&pe)?;
    let store = Store::open(&pe.join(FILE_NAME), Columns::Sequences)?;
    Keep::open(store, &path).map(Some)
}

fn process_locus(
    args: &Args,
    key: &str,
    ref_path: &Path,
    selected: Option<(&Keep, usize)>,
) -> io::Result<(String, String, u32)> {
    let sample_dir = &args.output;
    let best_path = sample_dir.join("results").join(format!("{key}.fasta"));

    if best_path.exists() {
        return Ok((key.to_owned(), "skipped".to_owned(), 0));
    }
    let timer = profile::start(Stage::Reads);
    let raw_reads = if let Some((keep, id)) = selected {
        if !keep.has_output(id) {
            return Ok((key.to_owned(), "no filtered file".to_owned(), 0));
        }
        selected_reads(keep, id, args.exhaust_seeds)?
    } else {
        let fasta_path = sample_dir.join("filtered").join(format!("{key}.fasta"));
        let fastq_path = sample_dir.join("filtered").join(format!("{key}.fq"));
        if fasta_path.exists() {
            read_sequences(&fasta_path, true, args.exhaust_seeds)?
        } else if fastq_path.exists() {
            read_sequences(&fastq_path, false, args.exhaust_seeds)?
        } else {
            return Ok((key.to_owned(), "no filtered file".to_owned(), 0));
        }
    };
    File::create(&best_path)?;
    let (reads, slice_len) = make_reads_dict(&raw_reads);
    if reads.is_empty() {
        fs::remove_file(&best_path)?;
        return Ok((key.to_owned(), "no reads".to_owned(), 0));
    }
    drop(timer);
    let mut reference = Reference::new(ref_path);
    let mut k = args.ka;
    if k == 0 {
        let _timer = profile::start(Stage::AutoK);
        k = calculate_kmer_size(
            &mut reference,
            &reads,
            slice_len,
            args.k_min,
            args.k_max,
            args.limit,
        )?;
    }
    if let Some(trace_root) = &args.trace_dir {
        write_read_trace(trace_root, key, &raw_reads, k)?;
    }
    if k <= 32 {
        assemble_locus::<u64>(args, key, reference, raw_reads, &reads, slice_len, k)
    } else {
        assemble_locus::<u128>(args, key, reference, raw_reads, &reads, slice_len, k)
    }
}

// Without a persistent dictionary, project the reference directly onto the
// read graph. Reference-only nodes were never eligible for graph traversal.
fn project_reference<K: GraphKey, Rank>(
    graph: &mut Graph<K, Rank>,
    reference: &mut Reference<'_>,
    k: usize,
    cache: Option<&Path>,
) -> io::Result<u32> {
    let _timer = profile::start(Stage::Reference);
    let mut update = |key, position, reverse, depth| {
        if let Some(node) = graph.get_mut(&K::from_kmer(key)) {
            if node.ref_depth == 0 {
                node.position = if reverse { 1000 - position } else { position };
                node.reverse = reverse;
            }
            node.ref_depth += depth;
        }
    };
    if cache.is_some() {
        let (reference, count) = make_ref_dict(reference.path, k, cache)?;
        for (key, info) in reference {
            update(key, info.position, info.reverse, info.depth);
        }
        Ok(count)
    } else {
        visit_reference(reference, k, |key, pos, rev| update(key, pos, rev, 1))
    }
}

fn assemble_locus<K: GraphKey>(
    args: &Args,
    key: &str,
    reference: Reference<'_>,
    raw_reads: Vec<String>,
    reads: &AHashMap<String, u32>,
    slice_len: usize,
    k: usize,
) -> io::Result<(String, String, u32)> {
    let timer = profile::start(Stage::Graph);
    if let Some(mut graph) = compact_graph::<K>(&raw_reads, k) {
        if args.trace_dir.is_some() {
            materialize_ranks(&mut graph);
        }
        drop(timer);
        drop(raw_reads);
        assemble_graph(args, key, reference, graph, reads, slice_len, k)
    } else {
        let graph = wide_graph::<K>(&raw_reads, k)?;
        drop(timer);
        drop(raw_reads);
        assemble_graph(args, key, reference, graph, reads, slice_len, k)
    }
}

fn assemble_graph<K: GraphKey, Rank: Copy + Ord + std::fmt::Display>(
    args: &Args,
    key: &str,
    mut reference: Reference<'_>,
    mut graph: Graph<K, Rank>,
    reads: &AHashMap<String, u32>,
    slice_len: usize,
    k: usize,
) -> io::Result<(String, String, u32)> {
    let ref_count = project_reference(
        &mut graph,
        &mut reference,
        k,
        args.reference_cache_dir.as_deref(),
    )?;
    drop(reference);
    let best_path = args.output.join("results").join(format!("{key}.fasta"));
    let all_path = args.output.join("contigs_all").join(format!("{key}.fasta"));
    let soft = if args.soft_boundary == -1 {
        slice_len / 2
    } else {
        args.soft_boundary.max(0) as usize
    };
    let timer = profile::start(Stage::Seeds);
    if args.limit > 0 {
        graph.retain(|_, info| info.depth > args.limit || info.ref_depth > 0);
    }
    if graph.len() < 3 {
        fs::remove_file(&best_path)?;
        return Ok((key.to_owned(), "insufficient genomic kmers".to_owned(), 0));
    }
    let depths: Vec<u32> = graph.values().map(|info| info.depth).collect();
    let q = quartile(depths).expect("non-empty graph");
    let upper = ((q.2 - q.0) * 1.5 + q.2) as u32;
    let mut seeds = Vec::new();
    for (&key, info) in &mut graph {
        if info.ref_depth != 0 {
            info.ref_depth = if info.depth > args.limit {
                (ref_count as f64
                    / ((info.ref_depth as i64 - ref_count as i64).unsigned_abs() + 1) as f64
                    * upper as f64) as u32
                    + 1
            } else {
                1
            };
        }
        info.depth = info.depth.min(upper);
        // Exon also visits one orientation per unanchored k-mer.
        if (info.position > 1 && info.position < 1000 && !info.reverse)
            || (args.exhaust_seeds
                && info.ref_depth == 0
                && key.into() <= reverse_kmer(key.into(), k))
        {
            seeds.push((
                key,
                info.depth,
                info.position,
                info.ref_depth,
                info.insertion_order,
            ));
        }
    }
    seeds.sort_unstable_by(|a, b| (b.3, b.1, a.4, a.0).cmp(&(a.3, a.1, b.4, b.0)));
    if let Some(trace_root) = &args.trace_dir {
        write_trace(trace_root, key, &graph, &seeds)?;
    }
    if seeds.is_empty() {
        fs::remove_file(&best_path)?;
        return Ok((key.to_owned(), "no seed".to_owned(), 0));
    }
    let initial = seeds.len();
    // Seed rank also answers membership queries. Discard sorting and trace
    // metadata before traversal, retaining the original rank for each key.
    let mut seeds: Vec<K> = seeds.into_iter().map(|s| s.0).collect();
    let seed_ranks: AHashMap<K, usize> =
        seeds.iter().enumerate().map(|(i, &key)| (key, i)).collect();
    let mut high = Vec::new();
    let mut low = Vec::new();
    let mut visited_seeds = vec![false; if args.exhaust_seeds { seeds.len() } else { 0 }];
    drop(timer);
    let timer = profile::start(Stage::Walk);
    let mut cursor = 0;
    let mut scratch = AHashSet::new();
    loop {
        let starting_seed = if args.exhaust_seeds {
            while cursor < seeds.len() && visited_seeds[cursor] {
                cursor += 1;
            }
            if cursor == seeds.len() {
                break;
            }
            seeds[cursor].into()
        } else {
            if seeds.is_empty() || seeds.len() as f64 <= initial as f64 * 0.5 {
                break;
            }
            seeds[0].into()
        };
        let search = ContigSearch {
            reads,
            slice_len,
            graph: &graph,
            seed: starting_seed,
            k,
            cov_min: args.cov_min,
            iteration: args.iteration,
            soft,
        };
        let (candidates, used, position) = if args.exhaust_seeds {
            get_unanchored_contig(search, true, std::mem::take(&mut scratch))
        } else {
            get_contigs(search)
        };
        let mut used_seed_count = 0;
        // Exhaustive walks insert both orientations together, even at the
        // starting seed. Count each distinct oriented seed exactly once.
        for &key in &used {
            if let Some(&rank) = seed_ranks.get(&K::from_kmer(key)) {
                used_seed_count += 1;
                if args.exhaust_seeds {
                    visited_seeds[rank] = true;
                }
            }
        }
        if args.exhaust_seeds {
            // Iteration scans the table capacity. Avoid retaining a very long
            // walk's allocation for every subsequent short fragment.
            if used.capacity() <= 256 {
                scratch = used;
            }
        } else {
            seeds.retain(|&seed| {
                let key = seed.into();
                key != starting_seed
                    && !used.contains(&key)
                    && !used.contains(&reverse_kmer(key, k))
            });
        }
        for candidate in candidates {
            let position = if args.exhaust_seeds
                && graph[&K::from_kmer(starting_seed)].ref_depth == 0
                && position < 0
            {
                -2
            } else {
                position
            };
            let record = (candidate, used_seed_count, position);
            if record.0.support as usize * slice_len > record.0.sequence.len() {
                high.push(record);
            } else {
                low.push(record);
            }
        }
    }
    drop(timer);
    let _timer = profile::start(Stage::Output);
    let low_quality = high.is_empty();
    let mut selected = if args.exhaust_seeds {
        high.extend(low);
        high
    } else if low_quality {
        low
    } else {
        high
    };
    if selected.is_empty() {
        fs::remove_file(&best_path)?;
        return Ok((key.to_owned(), "no contigs".to_owned(), 0));
    }
    selected.sort_by_key(|entry| std::cmp::Reverse((entry.0.support, entry.0.weight)));
    let mut all = BufWriter::new(File::create(&all_path)?);
    for (candidate, seed_count, position) in &selected {
        writeln!(
            all,
            ">contig_{}_{}_{}_{}_{}",
            candidate.sequence.len(),
            seed_count,
            position,
            candidate.weight,
            candidate.support
        )?;
        writeln!(all, "{}", candidate.sequence)?;
    }
    all.flush()?;
    let (candidate, seed_count, position) = &selected[0];
    let mut best = File::create(&best_path)?;
    writeln!(
        best,
        ">contig_{}_{}_{}_{}_{}",
        candidate.sequence.len(),
        seed_count,
        position,
        candidate.weight,
        candidate.support
    )?;
    writeln!(best, "{}", candidate.sequence)?;
    Ok((
        key.to_owned(),
        if low_quality {
            "low quality"
        } else {
            "success"
        }
        .to_owned(),
        candidate.support,
    ))
}

fn main() -> io::Result<()> {
    profile::init();
    let args = parse_args();
    fs::create_dir_all(args.output.join("results"))?;
    fs::create_dir_all(args.output.join("contigs_all"))?;
    let started = Instant::now();
    let refs = fasta_files(&args.reference)?;
    let keep = selection(&args.output)?;
    let index = keep.as_ref().map(Keep::index).unwrap_or_default();
    if keep.is_some()
        && (index.len() != refs.len()
            || refs
                .iter()
                .any(|(name, _)| !index.contains_key(name.as_str())))
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "TSR reference family mismatch",
        ));
    }
    let mut results = BTreeMap::new();
    for (key, path) in &refs {
        let selected = keep.as_ref().map(|k| (k, index[key.as_str()]));
        let (name, status, value) = process_locus(&args, key, path, selected)?;
        if status != "skipped" {
            results.insert(name, (status, value));
        }
    }
    let mut output = File::create(args.output.join("result_dict.txt"))?;
    for (key, (status, value)) in results {
        writeln!(output, "{key},{status},{value},")?;
    }
    profile::report();
    println!("Time cost: {:?}", started.elapsed());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn make_graph<K: GraphKey>(reads: &[String], k: usize) -> Graph<K> {
        let mut graph = compact_graph(reads, k).expect("small fixture");
        materialize_ranks(&mut graph);
        graph
    }

    #[test]
    fn compact_rank_and_stamp_bounds() {
        assert_eq!(std::mem::size_of::<KmerInfo>(), 16);
        assert_eq!(compact_capacity(100, 1025), Some(256));
        let limit = u32::MAX as usize;
        assert_eq!(
            compact_capacity(limit - 1, limit - 1),
            Some((limit - 1) / 4)
        );
        assert_eq!(compact_capacity(limit, 10), None);
        assert_eq!(compact_capacity(10, limit), None);
        assert_eq!(compact_capacity(10, usize::MAX), None);
    }

    #[test]
    fn one_depth_per_read_keeps_all_predecessors_and_resets_stamps() {
        let reads = ["AACACGACTAC".to_owned(), "GAC".to_owned(), "A".to_owned()];
        let graph = make_graph::<u64>(&reads, 2);
        let node = &graph[&(encode(b"AC").unwrap() as u64)];
        assert_eq!(node.depth, 2);
        assert_eq!(node.incoming, 0b1111);
        assert!(graph.values().all(|n| n.ref_depth == 0));
    }

    #[test]
    fn quartiles_preserve_half_boundaries() {
        assert_eq!(quartile(vec![]), None);
        assert_eq!(quartile(vec![7]), Some((7., 7., 7., 8)));
        assert_eq!(quartile(vec![8, 1, 4, 2]), Some((1.5, 3., 6., 9)));
        assert_eq!(quartile(vec![3, 8, 1, 4, 2]), Some((1.5, 3., 6., 9)));
    }

    #[test]
    fn auto_k_matches_across_counting_strategies() {
        let template = "AAAACGTCTAGGTGTGCCCCAAAACGTCCGATATCGGTCCACTGGTGGCGATGTCGATAGTACT";
        let mut reads = AHashMap::new();
        for i in 0..12 {
            let mut seq = template.as_bytes().to_vec();
            seq[i] = if seq[i] == b'A' { b'C' } else { b'A' };
            reads.insert(String::from_utf8(seq).unwrap(), 1);
        }
        // Repeating the reference switches to read-side indexing without
        // changing the ratio between any two candidate scores.
        let short = vec![template.as_bytes().to_vec()];
        let long = vec![template.as_bytes().to_vec(); 12];
        for limit in [0, 2, 11, 12, u32::MAX] {
            for min in [21, 31, 33] {
                let choose = |seqs: &[Vec<u8>]| {
                    select_k::<u128>(seqs, &reads, template.len(), min, 51, limit).unwrap()
                };
                let k = choose(&short);
                assert_eq!(k, choose(&long));
                if limit == 2 {
                    assert!(k > min);
                }
                if min <= 32 {
                    for seqs in [&short, &long] {
                        assert_eq!(
                            k,
                            select_k::<u64>(seqs, &reads, template.len(), min, 51, limit).unwrap()
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn deferred_order_matches_dense_order_after_filtering() {
        let reads = ["AACGTTGT", "CCCGTATC", "TATTACAG", "AACGTTGT"].map(String::from);
        for k in 1..=7 {
            let graph = compact_graph::<u64>(&reads, k).unwrap();
            let wide = wide_graph::<u64>(&reads, k).unwrap();
            for limit in 0..=2 {
                let mut keys: Vec<_> = graph
                    .iter()
                    .filter(|(_, v)| v.depth > limit)
                    .map(|(&key, _)| key)
                    .collect();
                keys.sort_unstable_by_key(|key| (graph[key].insertion_order, *key));
                assert!(keys
                    .windows(2)
                    .all(|w| wide[&w[0]].insertion_order < wide[&w[1]].insertion_order));
            }
        }
    }

    #[test]
    fn canonical_auto_k_counts_match_explicit_strands() {
        let read = "AAAACGTCTAGGTGTGCCCCAAAACGTCCGATATCGGTCCACTGGTGGCGATGTCGATAGTACT";
        let rc = reverse_complement(read);
        for k in (1..=63).step_by(2) {
            let mut observed = BTreeMap::new();
            canonical_windows::<u128>(read.as_bytes(), k, |key| {
                *observed.entry(key).or_insert(0u32) += 1;
            });
            let mut original = BTreeMap::new();
            for strand in [read, rc.as_str()] {
                for bases in strand.as_bytes().windows(k) {
                    *original.entry(encode(bases).unwrap()).or_insert(0u32) += 1;
                }
            }
            for (key, count) in original {
                assert_eq!(observed[&key.min(reverse_kmer(key, k))], count);
            }
        }
    }

    #[test]
    fn support_preserves_omitted_first_window_and_match_span() {
        let reads = AHashMap::from_iter([("AAA".to_owned(), 2), ("CGT".to_owned(), 5)]);
        assert_eq!(support_span("AAAT", 3, &reads), (0, 0));
        assert_eq!(support_span("AAAACGT", 3, &reads), (7, 6));
        assert_eq!(support_span("AAAAA", 3, &reads), (4, 4));
    }

    #[test]
    fn streamed_reference_matches_cold_and_warm_dictionaries() -> io::Result<()> {
        let root = std::env::temp_dir().join(format!("tipseek-projection-{}", std::process::id()));
        fs::create_dir_all(&root)?;
        let path = root.join("ref.fa");
        fs::write(&path, ">one\nTTCGGGACGTTCCNNNTTAA\n>two\nTTAAATTCGGGACG\n")?;
        let reads = ["TTCGGGACGTTCC".to_owned(), "TTAAATTCG".to_owned()];
        let run = |dir: Option<&Path>| -> io::Result<_> {
            let mut graph = make_graph::<u64>(&reads, 5);
            assert_eq!(
                project_reference(&mut graph, &mut Reference::new(&path), 5, dir)?,
                2
            );
            Ok(graph
                .into_iter()
                .map(|(key, n)| (key, (n.position, n.reverse, n.ref_depth)))
                .collect::<BTreeMap<_, _>>())
        };
        let direct = run(None)?;
        assert!(direct.values().any(|v| v.2 > 1));
        assert_eq!(direct, run(Some(&root))?);
        assert_eq!(direct, run(Some(&root))?);
        fs::remove_dir_all(root)
    }

    #[test]
    fn packed_graph_matches_independent_windows_for_every_supported_k() {
        let reads = vec![
            "TGCAAAGTGCATACGGTGATTTGGCAGAGCTAACCTATTTGTCCGCCTACTGACTCTGCTTTGACTGTACTA".to_owned(),
            "ACGT".repeat(20),
            "AAAAACAAAAGAAAATAAAA".repeat(4),
            "T".repeat(65),
            "ACGT".to_owned(),
        ];
        for k in 1..=63 {
            // Slow oracle: enumerate complete windows on each strand, then
            // count each destination once per read in ascending numeric order.
            let mut expected = BTreeMap::new();
            for read in &reads {
                let mut per_read = BTreeMap::<u128, u8>::new();
                for strand in [read.clone(), reverse_complement(read)] {
                    for window in strand.as_bytes().windows(k + 1) {
                        let key = encode(&window[1..]).unwrap();
                        *per_read.entry(key).or_default() |= 1 << base_code(window[0]).unwrap();
                    }
                }
                for (key, mask) in per_read {
                    let rank = expected.len();
                    let node = expected.entry(key).or_insert((0u32, rank, 0u8));
                    node.0 += 1;
                    node.2 |= mask;
                }
            }
            fn snapshot<K: GraphKey, R: TryInto<usize> + std::fmt::Debug>(
                graph: Graph<K, R>,
            ) -> BTreeMap<u128, (u32, usize, u8)>
            where
                R::Error: std::fmt::Debug,
            {
                graph
                    .into_iter()
                    .map(|(key, n)| {
                        (
                            key.into(),
                            (n.depth, n.insertion_order.try_into().unwrap(), n.incoming),
                        )
                    })
                    .collect()
            }
            assert_eq!(snapshot(make_graph::<u128>(&reads, k)), expected);
            assert_eq!(snapshot(wide_graph::<u128>(&reads, k).unwrap()), expected);
            if k <= 32 {
                assert_eq!(snapshot(make_graph::<u64>(&reads, k)), expected);
                assert_eq!(snapshot(wide_graph::<u64>(&reads, k).unwrap()), expected);
            }
        }
    }

    #[test]
    fn rolling_reference_preserves_strand_order_and_odd_slice_offsets() {
        let reads = vec![
            "GACTTATGCA".to_owned(),
            "CAGTCGTAGTT".to_owned(),
            "ACA".to_owned(),
        ];
        let (actual, len) = make_reads_dict(&reads);
        let mut expected = AHashMap::new();
        for read in &reads {
            let rc = reverse_complement(read);
            for k in 1..=read.len() {
                let mut windows = Vec::new();
                for_each_rc_kmer_rtl(read.as_bytes(), k, 0, |key, i| {
                    assert_eq!(windows.len(), i);
                    windows.push(key);
                });
                assert_eq!(
                    windows,
                    rc.as_bytes()
                        .windows(k)
                        .rev()
                        .map(|s| encode(s).unwrap())
                        .collect::<Vec<_>>()
                );
            }
            if read.len() >= len {
                let start = (read.len() - len) / 2;
                for strand in [read, &rc] {
                    *expected
                        .entry(strand[start..start + len].to_owned())
                        .or_insert(0) += 1;
                }
            }
        }
        assert_eq!(actual, expected);
    }

    #[test]
    fn ambiguous_read_bases_are_path_boundaries_in_exon_mode() {
        let sequence = "AACGTNNNTTGCA";
        let segments = known_read_segments(sequence);
        assert_eq!(segments, vec!["AACGT", "TTGCA"]);
        assert!(make_graph::<u64>(&segments, 5).is_empty());
        assert_eq!(known_read_segments("NNNN"), Vec::<String>::new());
        assert_eq!(known_read_segments("acguNta"), vec!["ACGT", "TA"]);
        assert_eq!(
            String::from_utf8(normalize_dna(sequence)).unwrap(),
            "AACGTTTGCA"
        );
    }

    #[test]
    fn observed_edges_remove_only_unobserved_branches() {
        let k = 5;
        let raw = vec!["TAACGATC".to_owned(), "TCGATTG".to_owned()];
        // AACGA -> ACGAT -> CGATC is read-supported. CGATT is
        // also a graph node, but ACGATT was never observed in a read.
        let make = |reads: &[String]| {
            let mut graph = make_graph::<u128>(reads, k);
            graph.retain(|&key, _| {
                ["AACGA", "ACGAT", "CGATC", "CGATT"].contains(&decode(key, k).as_str())
            });
            graph
        };
        let graph = make(&raw);
        let reads = AHashMap::new();
        let search = |graph| ContigSearch {
            reads: &reads,
            slice_len: 10,
            graph,
            seed: encode(b"AACGA").unwrap(),
            k,
            cov_min: 0.0,
            iteration: 100,
            soft: 0,
        };
        assert_eq!(
            get_unanchored_contig(search(&graph), false, AHashSet::new()).0[0].sequence,
            "AACGAT"
        );
        assert_eq!(
            get_unanchored_contig(search(&graph), true, AHashSet::new()).0[0].sequence,
            "AACGATC"
        );
        let mut actual_branch = raw;
        actual_branch.push("AACGATT".into());
        let graph = make(&actual_branch);
        assert_eq!(
            get_unanchored_contig(search(&graph), true, AHashSet::new()).0[0].sequence,
            "AACGAT"
        );
    }

    #[test]
    fn unanchored_rescue_does_not_choose_a_branch_or_loop_forever() {
        let raw = vec!["AAACCC".to_owned(), "AAAGGG".to_owned()];
        let graph = make_graph::<u128>(&raw, 3);
        let reads = AHashMap::new();
        let (paths, _, position) = get_unanchored_contig(
            ContigSearch {
                reads: &reads,
                slice_len: 5,
                graph: &graph,
                seed: encode(b"AAA").unwrap(),
                k: 3,
                cov_min: 0.0,
                iteration: 100,
                soft: 0,
            },
            false,
            AHashSet::new(),
        );
        assert_eq!(position, -2);
        assert_eq!(paths[0].sequence, "AAA");
        let graph = make_graph::<u128>(&["ATGATGATG".to_owned()], 3);
        let (paths, used, _) = get_unanchored_contig(
            ContigSearch {
                reads: &reads,
                slice_len: 5,
                graph: &graph,
                seed: encode(b"ATG").unwrap(),
                k: 3,
                cov_min: 0.0,
                iteration: 100,
                soft: 0,
            },
            false,
            AHashSet::new(),
        );
        assert!(used.len() <= graph.len());
        assert!(paths[0].sequence.len() <= graph.len() + 3);
    }
    #[test]
    fn reference_cache_round_trip_and_rebuilds_invalid_files() -> io::Result<()> {
        let root =
            std::env::temp_dir().join(format!("gm2-original-cache-test-{}", std::process::id()));
        let reference = root.join("reference.fasta");
        let cache = root.join("cache");
        fs::create_dir_all(&cache)?;
        fs::write(
            &reference,
            b">one\nACGTACGTACGTACGT\n>two\nTGCATGCATGCATGCA\n",
        )?;

        let expected = build_ref_dict(&reference, 5)?;
        let cold = make_ref_dict(&reference, 5, Some(&cache))?;
        assert_eq!(cold, expected);
        let mut cache_files: Vec<_> = fs::read_dir(&cache)?
            .map(|entry| entry.unwrap().path())
            .collect();
        assert_eq!(cache_files.len(), 1);
        let cache_path = cache_files.pop().unwrap();
        let original_bytes = fs::read(&cache_path)?;

        let warm = make_ref_dict(&reference, 5, Some(&cache))?;
        assert_eq!(warm, expected);
        assert_eq!(fs::read(&cache_path)?, original_bytes);

        let path_len = u32::from_le_bytes(original_bytes[20..24].try_into().unwrap()) as usize;
        let size_offset = 24 + path_len;
        let mtime_offset = size_offset + 8;
        let mut corruptions = Vec::new();
        let mut bad_magic = original_bytes.clone();
        bad_magic[0] ^= 0xff;
        corruptions.push(bad_magic);
        for offset in [8usize, 12, 16] {
            let mut bytes = original_bytes.clone();
            bytes[offset..offset + 4].copy_from_slice(&99u32.to_le_bytes());
            corruptions.push(bytes);
        }
        let mut bad_path = original_bytes.clone();
        bad_path[24] ^= 1;
        corruptions.push(bad_path);
        let mut bad_size = original_bytes.clone();
        bad_size[size_offset..size_offset + 8].copy_from_slice(&99u64.to_le_bytes());
        corruptions.push(bad_size);
        let mut bad_mtime = original_bytes.clone();
        bad_mtime[mtime_offset..mtime_offset + 16].copy_from_slice(&99u128.to_le_bytes());
        corruptions.push(bad_mtime);
        for corrupted in corruptions {
            fs::write(&cache_path, corrupted)?;
            assert_eq!(make_ref_dict(&reference, 5, Some(&cache))?, expected);
            assert_eq!(fs::read(&cache_path)?, original_bytes);
        }

        fs::write(&cache_path, &original_bytes[..12])?;
        assert_eq!(make_ref_dict(&reference, 5, Some(&cache))?, expected);
        assert_eq!(fs::read(&cache_path)?, original_bytes);
        assert!(!fs::read_dir(&cache)?.any(|entry| entry
            .unwrap()
            .path()
            .to_string_lossy()
            .ends_with(".tmp")));

        fs::remove_dir_all(root)?;
        Ok(())
    }
}
