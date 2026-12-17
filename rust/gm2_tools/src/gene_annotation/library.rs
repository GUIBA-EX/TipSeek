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

fn scan(s: &[u8], mut visit: impl FnMut(u64, usize) -> bool) {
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
        let key = f.min(r);
        let hash = key.wrapping_mul(0x9e3779b97f4a7c15);
        if hash >> 60 == 0 && !visit(key, (hash >> 34) as usize) {
            break;
        }
    }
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
    fn classify(&self, u: &[u8], v: &[u8]) -> Option<usize> {
        let mut found = None;
        for seq in [u, v] {
            scan(seq, |k, h| {
                if self.present[h / 64] & (1 << (h % 64)) != 0 {
                    if let Some(&id) = self.words.get(&k) {
                        if id != AMBIG {
                            if found.is_some_and(|x| x != id) {
                                found = Some(AMBIG);
                                return false;
                            }
                            found = Some(id);
                        }
                    }
                }
                true
            });
            if found == Some(AMBIG) {
                return None;
            }
        }
        found.map(|i| i as usize)
    }
}

type Mate = Vec<(Vec<u8>, Vec<u8>)>;
const BATCH: usize = 1024;
fn batch(reader: &mut FastxReader, mate: u8) -> io::Result<Mate> {
    let mut v = Vec::with_capacity(BATCH);
    while v.len() < BATCH {
        let Some(mut r) = reader.next_record()? else {
            break;
        };
        if let Some(end) = r.header.iter().position(u8::is_ascii_whitespace) {
            r.header.truncate(end)
        }
        if r.header.ends_with(&[b'/', mate]) {
            r.header.truncate(r.header.len() - 2);
        }
        if r.header.len() < 2
            || r.sequence.is_empty()
            || !r.sequence.iter().all(u8::is_ascii_alphabetic)
        {
            return Err(io::Error::other("invalid paired library record"));
        }
        r.sequence.make_ascii_uppercase();
        v.push((r.header, r.sequence));
    }
    Ok(v)
}
#[derive(Default)]
struct Pool {
    buffers: Vec<Vec<u8>>,
    pairs: usize,
    assigned: usize,
}
type Hits = Vec<(usize, Vec<u8>, Vec<u8>)>;
fn classify(index: &Index, a: Mate, b: Mate) -> io::Result<Hits> {
    if a.len() != b.len() {
        return Err(io::Error::other("library mate counts differ"));
    }
    let mut hits = Vec::new();
    for ((x, u), (y, v)) in a.into_iter().zip(b) {
        if x != y {
            return Err(io::Error::other("library mate IDs differ"));
        }
        if let Some(f) = index.classify(&u, &v) {
            hits.push((f, u, v));
        }
    }
    Ok(hits)
}
impl Pool {
    fn write(&mut self, dir: &Path, families: &[&str], hits: Hits) -> io::Result<()> {
        self.assigned += hits.len();
        for (i, u, v) in hits {
            let data = &mut self.buffers[i];
            data.extend(u);
            data.push(b'\t');
            data.extend(v);
            data.push(b'\n');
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
    let mut index = Index::new();
    for (i, p) in panel.values().enumerate() {
        for record in read_dna_fasta(p)? {
            index.insert(i as u32, record.sequence.as_bytes());
        }
    }
    let mut report = fs::File::create(out.join("manifest/library_scan.tsv"))?;
    writeln!(report, "sample\tpairs\tassigned_pairs\tindexed_words")?;
    for (sample, mates) in paths {
        let pool = dispatch(
            &index,
            &mates,
            &families,
            &out.join("library_pool").join(&sample),
            workers,
        )?;
        writeln!(
            report,
            "{sample}\t{}\t{}\t{}",
            pool.pairs,
            pool.assigned,
            index.words.len()
        )?;
        eprintln!(
            "SCO library {sample} assigned {} / {} pairs",
            pool.assigned, pool.pairs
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
