//! Single-pass paired library dispatch against the complete nucleotide panel.
//! The sparse membership filter is a negative cache, never a source of calls.
use super::read_dna_fasta;
use crate::fastx::{FastxFormat, FastxReader};
use std::{
    collections::{BTreeMap, BTreeSet, HashMap},
    fs::{self, OpenOptions},
    io::{self, Write},
    path::{Path, PathBuf},
    sync::mpsc,
    thread,
};

const K: usize = 19;
const MASK: u64 = (1 << (2 * K)) - 1;
const AMBIG: u32 = u32::MAX;

mod cache;

#[inline]
fn sample(key: u64, visit: &mut impl FnMut(u64, usize) -> bool) -> bool {
    let hash = key.wrapping_mul(0x9e3779b97f4a7c15);
    hash >> 60 != 0 || visit(key, (hash >> 34) as usize)
}

fn scalar(s: &[u8], visit: &mut impl FnMut(u64, usize) -> bool) -> bool {
    let (mut f, mut r, mut n) = (0u64, 0u64, 0usize);
    for &c in s {
        let x = match c {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => {
                n = 0;
                f = 0;
                r = 0;
                continue;
            }
        };
        f = ((f << 2) | x) & MASK;
        r = (r >> 2) | ((3 - x) << (2 * K - 2));
        n += 1;
        if n < K {
            continue;
        }
        if !sample(f.min(r), visit) {
            return false;
        }
    }
    true
}

// Pack a full block in both orientations. Adjacent blocks overlap by K-1,
// so shifting out one base visits the same windows in the same order.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,bmi2")]
unsafe fn packed(mut s: &[u8], visit: &mut impl FnMut(u64, usize) -> bool) {
    use std::arch::x86_64::*;
    const STEP: usize = 32 - K + 1;
    const EVEN: u64 = 0x5555_5555_5555_5555;
    while s.len() >= 32 {
        // SAFETY: the loop guard guarantees a full unaligned vector.
        let v = unsafe { _mm256_loadu_si256(s.as_ptr().cast()) };
        let a = _mm256_cmpeq_epi8(v, _mm256_set1_epi8(b'A' as i8));
        let c = _mm256_cmpeq_epi8(v, _mm256_set1_epi8(b'C' as i8));
        let g = _mm256_cmpeq_epi8(v, _mm256_set1_epi8(b'G' as i8));
        let t = _mm256_cmpeq_epi8(v, _mm256_set1_epi8(b'T' as i8));
        let gt = _mm256_or_si256(g, t);
        if _mm256_movemask_epi8(_mm256_or_si256(_mm256_or_si256(a, c), gt)) != -1 {
            if !scalar(&s[..32], visit) {
                return;
            }
        } else {
            let low = _mm256_movemask_epi8(_mm256_or_si256(c, t)) as u32;
            let high = _mm256_movemask_epi8(gt) as u32;
            let packed = _pdep_u64(low as u64, EVEN) | _pdep_u64(high as u64, !EVEN);
            let mut rc = !packed;
            let mut forward = ((packed >> 1 & EVEN) | ((packed & EVEN) << 1)).reverse_bits();
            for _ in 0..STEP {
                if !sample((forward >> (64 - 2 * K)).min(rc & MASK), visit) {
                    return;
                }
                forward <<= 2;
                rc >>= 2;
            }
        }
        s = &s[STEP..];
    }
    scalar(s, visit);
}

fn scan(s: &[u8], mut visit: impl FnMut(u64, usize) -> bool) {
    #[cfg(target_arch = "x86_64")]
    if s.len() >= 32 && is_x86_feature_detected!("avx2") && is_x86_feature_detected!("bmi2") {
        // SAFETY: checked both required features on the executing CPU.
        return unsafe { packed(s, &mut visit) };
    }
    scalar(s, &mut visit);
}

struct Index {
    words: HashMap<u64, u32>,
    present: Vec<u64>,
}
impl Index {
    fn new() -> Self {
        Self {
            words: HashMap::new(),
            present: vec![0; 1 << 20],
        }
    }
    fn insert(&mut self, id: u32, seq: &[u8]) {
        scan(seq, |k, h| {
            self.present[h / 64] |= 1 << (h % 64);
            let v = self.words.entry(k).or_insert(id);
            if *v != id {
                *v = AMBIG;
            }
            true
        });
    }
    fn lookup(&self, keys: &[u64], found: &mut Option<u32>) -> bool {
        for key in keys {
            if let Some(&id) = self.words.get(key) {
                if id != AMBIG {
                    if found.is_some_and(|x| x != id) {
                        return false;
                    }
                    *found = Some(id);
                }
            }
        }
        true
    }
    fn classify(&self, u: &[u8], v: &[u8]) -> Option<usize> {
        let mut found = None;
        let mut keys = [0; 32];
        let mut len = 0;
        let mut consistent = true;
        for seq in [u, v] {
            scan(seq, |k, h| {
                if self.present[h / 64] & (1 << (h % 64)) != 0 {
                    keys[len] = k;
                    len += 1;
                    if len == keys.len() {
                        len = 0;
                        consistent = self.lookup(&keys, &mut found);
                    }
                }
                consistent
            });
            if !consistent {
                return None;
            }
        }
        if !self.lookup(&keys[..len], &mut found) {
            return None;
        }
        found.map(|i| i as usize)
    }
}

const BATCH: usize = 1024;
struct Mate {
    data: Vec<u8>,
    bounds: Vec<(usize, usize)>,
}
impl Mate {
    fn len(&self) -> usize {
        self.bounds.len()
    }
    fn is_empty(&self) -> bool {
        self.bounds.is_empty()
    }
    fn records(&self) -> impl Iterator<Item = (&[u8], &[u8])> {
        let mut start = 0;
        self.bounds.iter().map(move |&(mid, end)| {
            let record = (&self.data[start..mid], &self.data[mid..end]);
            start = end;
            record
        })
    }
}

fn batch(reader: &mut FastxReader, mate: u8) -> io::Result<Mate> {
    let mut v = Mate {
        data: Vec::with_capacity(BATCH * 224),
        bounds: Vec::with_capacity(BATCH),
    };
    let mut r = crate::fastx::FastxRecord::default();
    while v.len() < BATCH && reader.read_fastq_into(&mut r)? {
        let name = r.header.split(u8::is_ascii_whitespace).next().unwrap();
        let name = name.strip_suffix(&[b'/', mate]).unwrap_or(name);
        if name.len() < 2
            || r.sequence.is_empty()
            || !r.sequence.iter().all(u8::is_ascii_alphabetic)
        {
            return Err(io::Error::other("invalid paired library record"));
        }
        r.sequence.make_ascii_uppercase();
        v.data.extend_from_slice(name);
        let mid = v.data.len();
        v.data.extend_from_slice(&r.sequence);
        v.bounds.push((mid, v.data.len()));
    }
    Ok(v)
}
#[derive(Default)]
struct Pool {
    buffers: Vec<Vec<u8>>,
    pairs: usize,
    assigned: usize,
}
#[derive(Default)]
struct Hits {
    bytes: Vec<u8>,
    ends: Vec<(usize, usize)>,
}
fn classify(index: &Index, a: Mate, b: Mate) -> io::Result<Hits> {
    if a.len() != b.len() {
        return Err(io::Error::other("library mate counts differ"));
    }
    let mut hits = Hits::default();
    for ((x, u), (y, v)) in a.records().zip(b.records()) {
        if x != y {
            return Err(io::Error::other("library mate IDs differ"));
        }
        if let Some(f) = index.classify(u, v) {
            hits.bytes.extend_from_slice(u);
            hits.bytes.push(b'\t');
            hits.bytes.extend_from_slice(v);
            hits.bytes.push(b'\n');
            hits.ends.push((f, hits.bytes.len()));
        }
    }
    Ok(hits)
}
impl Pool {
    fn write(&mut self, dir: &Path, families: &[&str], hits: Hits) -> io::Result<()> {
        self.assigned += hits.ends.len();
        let mut start = 0;
        for (i, end) in hits.ends {
            let data = &mut self.buffers[i];
            data.extend_from_slice(&hits.bytes[start..end]);
            start = end;
            if data.len() >= 16384 {
                flush(dir, families[i], data)?;
            }
        }
        Ok(())
    }
}
fn flush(dir: &Path, id: &str, data: &mut Vec<u8>) -> io::Result<()> {
    if !data.is_empty() {
        OpenOptions::new()
            .create(true)
            .append(true)
            .open(dir.join(format!("{id}.pairs")))?
            .write_all(data)?;
        data.clear();
    }
    Ok(())
}

fn dispatch(
    index: &Index,
    paths: &[PathBuf; 2],
    families: &[&str],
    dir: &Path,
    workers: usize,
) -> io::Result<Pool> {
    fs::create_dir_all(dir)?;
    let mut pool = Pool {
        buffers: vec![Vec::new(); families.len()],
        ..Default::default()
    };
    if workers < 4 {
        let mut a = FastxReader::open(&paths[0], FastxFormat::Fastq)?;
        let mut b = FastxReader::open(&paths[1], FastxFormat::Fastq)?;
        loop {
            let u = batch(&mut a, b'1')?;
            let v = batch(&mut b, b'2')?;
            if u.is_empty() && v.is_empty() {
                break;
            }
            pool.pairs += u.len();
            pool.write(dir, families, classify(index, u, v)?)?;
        }
    } else {
        thread::scope(|scope| -> io::Result<()> {
            let readers: Vec<_> = paths
                .iter()
                .enumerate()
                .map(|(i, path)| {
                    let (tx, rx) = mpsc::sync_channel(2);
                    scope.spawn(move || {
                        let run = || -> io::Result<()> {
                            let mut reader = FastxReader::open(path, FastxFormat::Fastq)?;
                            loop {
                                let x = batch(&mut reader, b'1' + i as u8)?;
                                let done = x.is_empty();
                                if tx.send(Ok(x)).is_err() || done {
                                    return Ok(());
                                }
                            }
                        };
                        if let Err(e) = run() {
                            let _ = tx.send(Err(e));
                        }
                    });
                    rx
                })
                .collect();
            // Bounded queues and round-robin retirement preserve pair order.
            let lanes: Vec<_> = (0..(workers - 3).min(12))
                .map(|_| {
                    let (tx, rx) = mpsc::sync_channel::<(Mate, Mate)>(1);
                    let (result, out) = mpsc::sync_channel(1);
                    scope.spawn(move || {
                        for (x, y) in rx {
                            if result.send(classify(index, x, y)).is_err() {
                                break;
                            }
                        }
                    });
                    (tx, out)
                })
                .collect();
            let err = |_| io::Error::other("library worker stopped");
            let mut sent = 0;
            let mut done = 0;
            loop {
                let a = readers[0].recv().map_err(err)??;
                let b = readers[1].recv().map_err(err)??;
                if a.is_empty() && b.is_empty() {
                    break;
                }
                if a.len() != b.len() {
                    return Err(io::Error::other("library mate counts differ"));
                }
                pool.pairs += a.len();
                if sent - done == lanes.len() {
                    pool.write(
                        dir,
                        families,
                        lanes[done % lanes.len()].1.recv().map_err(err)??,
                    )?;
                    done += 1;
                }
                lanes[sent % lanes.len()]
                    .0
                    .send((a, b))
                    .map_err(|_| io::Error::other("library dispatch failed"))?;
                sent += 1;
            }
            while done < sent {
                pool.write(
                    dir,
                    families,
                    lanes[done % lanes.len()].1.recv().map_err(err)??,
                )?;
                done += 1;
            }
            Ok(())
        })?;
    }
    if pool.pairs == 0 {
        return Err(io::Error::other("empty paired library"));
    }
    for (id, buf) in families.iter().zip(&mut pool.buffers) {
        flush(dir, id, buf)?
    }
    Ok(pool)
}

pub fn prepare(
    manifest: &Path,
    panel: &BTreeMap<String, PathBuf>,
    samples: &BTreeSet<&str>,
    out: &Path,
    workers: usize,
) -> io::Result<()> {
    let mut input = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_path(manifest)?;
    if !input.headers()?.iter().eq(["sample", "read1", "read2"]) {
        return Err(io::Error::other(
            "expected library columns sample, read1, read2",
        ));
    }
    let mut paths = BTreeMap::new();
    let base = manifest.parent().unwrap_or(Path::new("."));
    for row in input.records() {
        let row = row?;
        let a = fs::canonicalize(base.join(&row[1]))?;
        let b = fs::canonicalize(base.join(&row[2]))?;
        if !samples.contains(&row[0])
            || a == b
            || !a.is_file()
            || !b.is_file()
            || paths.insert(row[0].to_owned(), [a, b]).is_some()
        {
            return Err(io::Error::other(
                "invalid library sample or paired input paths",
            ));
        }
    }
    if paths.len() != samples.len() {
        return Err(io::Error::other("missing library sample"));
    }
    let families: Vec<_> = panel.keys().map(String::as_str).collect();
    let root = std::env::var_os("TIPSEEK_LIBRARY_CACHE")
        .filter(|p| !p.is_empty())
        .map(PathBuf::from);
    let profile = std::env::var_os("TIPSEEK_SCO_PROFILE").as_deref() == Some("1".as_ref());
    let mut index = None;
    let mut hits = 0;
    let total = paths.len();
    let mut report = fs::File::create(out.join("manifest/library_scan.tsv"))?;
    writeln!(report, "sample\tpairs\tassigned_pairs\tindexed_words")?;
    for (sample, mates) in paths {
        let dir = out.join("library_pool").join(&sample);
        let start = std::time::Instant::now();
        let mut cache = None;
        let mut restored = None;
        if let Some(root) = &root {
            let entry = cache::Cache::new(root, cache::identity(panel, &sample, &mates)?);
            match entry.restore(&dir, &families) {
                Ok(c) => {
                    restored = Some(c);
                    hits += 1;
                }
                Err(e) if e.kind() == io::ErrorKind::NotFound => {}
                Err(e) => eprintln!("SCO library cache unusable for {sample}, rescanning: {e}"),
            }
            cache = Some(entry);
        }
        let loaded = start.elapsed();
        let counts = if let Some(c) = restored {
            c
        } else {
            if index.is_none() {
                let mut ix = Index::new();
                for (i, p) in panel.values().enumerate() {
                    for record in read_dna_fasta(p)? {
                        ix.insert(i as u32, record.sequence.as_bytes());
                    }
                }
                index = Some(ix);
            }
            let ix = index.as_ref().unwrap();
            let built = start.elapsed();
            let pool = dispatch(ix, &mates, &families, &dir, workers)?;
            let counts = cache::Counts {
                pairs: pool.pairs,
                assigned: pool.assigned,
                words: ix.words.len(),
            };
            drop(pool);
            let scanned = start.elapsed();
            if let Some(c) = &cache {
                if !c.matches(&cache::identity(panel, &sample, &mates)?) {
                    return Err(io::Error::other(
                        "library inputs changed during recruitment",
                    ));
                }
                if let Err(e) = c.store(&dir, &families, counts) {
                    eprintln!("Cannot save SCO library cache for {sample}: {e}");
                }
            }
            if profile {
                eprintln!(
                    "SCO_LIBRARY_TIMING\t{sample}\tindex={:.6}\tscan={:.6}\tstore={:.6}",
                    (built - loaded).as_secs_f64(),
                    (scanned - built).as_secs_f64(),
                    (start.elapsed() - scanned).as_secs_f64()
                );
            }
            counts
        };
        if restored.is_some()
            && !cache
                .as_ref()
                .unwrap()
                .matches(&cache::identity(panel, &sample, &mates)?)
        {
            return Err(io::Error::other(
                "library inputs changed during cache restore",
            ));
        }
        writeln!(
            report,
            "{sample}\t{}\t{}\t{}",
            counts.pairs, counts.assigned, counts.words
        )?;
        eprintln!(
            "SCO library {sample} assigned {} / {} pairs",
            counts.assigned, counts.pairs
        );
    }
    if profile {
        let misses = if root.is_some() { total - hits } else { 0 };
        eprintln!(
            "SCO_LIBRARY_CACHE\thits={hits}\tmisses={misses}\tdisabled={}",
            total - hits - misses
        );
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    fn sequence(mut seed: u64) -> String {
        (0..350)
            .map(|_| {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                b"ACGT"[(seed >> 62) as usize] as char
            })
            .collect()
    }
    #[test]
    fn exclude_shared_seeds_and_conflicting_mates() {
        let (a, b) = (sequence(3), sequence(11));
        let mut index = Index::new();
        index.insert(0, a.as_bytes());
        index.insert(1, b.as_bytes());
        let rc: Vec<_> = a
            .bytes()
            .rev()
            .map(|c| match c {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'A',
            })
            .collect();
        assert_eq!(index.classify(b"N", &rc), Some(0));
        assert_eq!(index.classify(a.as_bytes(), b.as_bytes()), None);
        index.insert(1, a.as_bytes());
        assert_eq!(index.classify(a.as_bytes(), &rc), None);
    }
    #[test]
    fn stable_parallel_dispatch_checks_mate_ids() {
        let dir = std::env::temp_dir().join(format!("ts-lib-{}", std::process::id()));
        fs::create_dir(&dir).unwrap();
        let paths = [dir.join("1.fq"), dir.join("2.fq")];
        let mut index = Index::new();
        let s = sequence(7);
        index.insert(0, s.as_bytes());
        for (i, p) in paths.iter().enumerate() {
            fs::write(
                p,
                format!("@a/{}\n{s}\n+\n{}\n", i + 1, "I".repeat(s.len())),
            )
            .unwrap();
        }
        for n in [1, 5] {
            let out = dir.join(n.to_string());
            let pool = dispatch(&index, &paths, &["f"], &out, n).unwrap();
            assert_eq!((pool.pairs, pool.assigned), (1, 1));
            assert_eq!(
                fs::read_to_string(out.join("f.pairs")).unwrap(),
                format!("{s}\t{s}\n")
            );
        }
        fs::write(&paths[1], "@b/2\nACGT\n+\nIIII\n").unwrap();
        for n in [1, 5] {
            assert!(dispatch(&index, &paths, &["f"], &dir, n).is_err());
        }
        fs::remove_dir_all(dir).unwrap();
    }
}

#[cfg(test)]
mod parity_tests {
    use super::*;
    #[test]
    fn all_seed_positions_match_scalar_including_ambiguous_blocks() {
        let mut seed = 123u64;
        let dna: Vec<_> = (0..480)
            .map(|_| {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                b"ACGT"[(seed >> 62) as usize]
            })
            .collect();
        let check = |s: &[u8]| {
            let mut expected = Vec::new();
            scalar(s, &mut |k, h| {
                expected.push((k, h));
                true
            });
            let mut got = Vec::new();
            scan(s, |k, h| {
                got.push((k, h));
                true
            });
            assert_eq!(got, expected);
            got.clear();
            scan(s, |k, h| {
                got.push((k, h));
                got.len() < 2
            });
            assert_eq!(got, &expected[..expected.len().min(2)]);
        };
        for i in 0..dna.len() {
            check(&dna[..i]);
            let mut variant = dna.clone();
            variant[i] = b'N';
            check(&variant);
        }
    }
    #[test]
    fn batch_boundaries_preserve_order_and_mate_conflicts() {
        let temp = tempfile::tempdir().unwrap();
        let paths = [temp.path().join("R1"), temp.path().join("R2")];
        let mut index = Index::new();
        let mut seq = String::new();
        let mut seed = 66u64;
        for _ in 0..3200 {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            seq.push(b"ACGT"[(seed >> 62) as usize] as char);
        }
        index.insert(0, seq.as_bytes());
        index.insert(1, b"AAAAAAAAAAAAAAAAAAA");
        assert_eq!(index.classify(seq.as_bytes(), b"AAAAAAAAAAAAAAAAAAA"), None);
        let mut files = [Vec::new(), Vec::new()];
        let mut expected = Vec::new();
        for i in 0..(BATCH * 2 + 3) {
            let s = &seq[i..i + 150];
            let t = &seq[i + 12..i + 162];
            for (j, read) in [s, t].iter().enumerate() {
                write!(
                    files[j],
                    "@read{i}/{} comment\r\n{}\r\n+\r\n{}\r\n",
                    j + 1,
                    read.to_lowercase(),
                    "I".repeat(read.len())
                )
                .unwrap();
            }
            if index.classify(s.as_bytes(), t.as_bytes()).is_some() {
                writeln!(expected, "{s}\t{t}").unwrap();
            }
        }
        for i in 0..2 {
            fs::write(&paths[i], &files[i]).unwrap();
        }
        for workers in [1, 4, 16] {
            let out = temp.path().join(workers.to_string());
            dispatch(&index, &paths, &["f", "other"], &out, workers).unwrap();
            assert_eq!(fs::read(out.join("f.pairs")).unwrap(), expected);
        }
    }
}
