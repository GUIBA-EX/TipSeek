use super::*;
use std::collections::HashSet;
use std::fs::File;
use std::io::{Read, Seek, SeekFrom};
use std::sync::{Arc, Mutex};

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Columns {
    Sequences,
    All,
}

struct Index {
    shared_bases: usize,
    shared_decoded: bool,
    directory_crc: u32,
    families: Vec<Family>,
    shared: Shared,
    file: Mutex<File>,
    columns: Columns,
}

#[derive(Clone)]
pub struct Store(Arc<Index>);

impl Store {
    pub(super) fn directory_crc(&self) -> u32 {
        self.0.directory_crc
    }
    pub(super) fn pairs(&self, id: usize) -> u64 {
        self.0.families[id].count
    }
    pub(super) fn has_qualities(&self) -> bool {
        self.0.columns == Columns::All
    }
    pub fn open(path: &Path, columns: Columns) -> io::Result<Self> {
        let file = File::open(path)?;
        let sample = sample_name(path)?;
        Ok(Self(Arc::new(load(file, &sample, Some(columns))?)))
    }

    /// Open one immutable, sequence-only evidence store. Decoded shared pairs
    /// replace their packed representation when the caller's budget allows.
    /// No quality bytes are read. A smaller budget keeps the packed path.
    pub fn open_evidence(path: &Path, budget: &mut usize) -> io::Result<Self> {
        let mut index = load(
            File::open(path)?,
            &sample_name(path)?,
            Some(Columns::Sequences),
        )?;
        let size = index.shared_bases;
        if size != 0 && size <= *budget {
            let pool = &mut index.shared;
            let mut decoded = Vec::with_capacity(size);
            let mut offsets = Vec::with_capacity(pool.offsets.len());
            let [mut left, mut right, mut q1, mut q2] = [const { Vec::new() }; 4];
            for (id, &(s, q)) in pool.offsets.iter().enumerate() {
                let (end_s, end_q) = pool
                    .offsets
                    .get(id + 1)
                    .copied()
                    .unwrap_or((pool.data.seq.len() as u32, size as u32));
                let mut seq = &pool.data.seq[s as usize..end_s as usize];
                codec::decode(
                    &mut seq,
                    &mut None,
                    [(&mut left, &mut q1), (&mut right, &mut q2)],
                )?;
                if !seq.is_empty() || left.len() + right.len() != (end_q - q) as usize {
                    return Err(invalid("invalid shared TSR sequence lengths"));
                }
                offsets.push((q, q + left.len() as u32));
                decoded.extend_from_slice(&left);
                decoded.extend_from_slice(&right);
            }
            pool.data.seq = decoded;
            pool.offsets = offsets;
            index.shared_decoded = true;
            *budget -= size;
        }
        Ok(Self(Arc::new(index)))
    }
    pub fn families(&self) -> impl Iterator<Item = (&str, u64)> {
        self.0.families.iter().map(|f| (f.name.as_str(), f.count))
    }

    pub fn family(&self, id: usize) -> io::Result<FamilyReader> {
        if id >= self.0.families.len() {
            return Err(invalid("unknown TSR family"));
        }
        Ok(FamilyReader {
            store: self.clone(),
            id,
            current: 0,
            remaining: 0,
            ordinal: 0,
            data: Data::default(),
            seq_pos: 0,
            qual_pos: 0,
            compressed: Vec::new(),
            decompressor: zstd::bulk::Decompressor::new()?,
        })
    }
}

pub(super) fn validate(file: File, sample: &str) -> io::Result<()> {
    load(file, sample, None).map(|_| ())
}

fn wide(src: &mut &[u8]) -> io::Result<u64> {
    Ok(u64::from_le_bytes(take(src, 8)?.try_into().unwrap()))
}

fn name<'a>(src: &mut &'a [u8]) -> io::Result<&'a str> {
    let n = number(src)? as usize;
    if n == 0 {
        return Err(invalid("empty TSR name"));
    }
    std::str::from_utf8(take(src, n)?).map_err(|_| invalid("invalid UTF-8 in TSR name"))
}

fn check(data: &[u8], crc: u32) -> io::Result<()> {
    if crc32fast::hash(data) != crc {
        return Err(invalid("TSR checksum mismatch"));
    }
    Ok(())
}

fn block(src: &mut &[u8]) -> io::Result<Block> {
    let b = Block {
        offset: wide(src)?,
        pairs: number(src)?,
        seq: number(src)?,
        qual: number(src)?,
        stored: number(src)?,
        codec: match number(src)? {
            0 => Quality::Raw,
            1 => Quality::Zstd,
            2 => Quality::Lz4,
            _ => return Err(invalid("unsupported TSR quality codec")),
        },
        seq_crc: number(src)?,
        qual_crc: number(src)?,
    };
    if b.pairs == 0
        || b.pairs as usize > MAX_PAIRS
        || b.seq < 5 * b.pairs
        || b.seq as u64 + b.qual as u64 > MAX_BLOCK as u64
        || b.stored > b.qual
        || (b.stored == b.qual) != (b.codec == Quality::Raw)
    {
        return Err(invalid("invalid TSR block lengths"));
    }
    Ok(b)
}

// Offsets in each family are ordered. Across families the blocks must tile the data area.
fn families(src: &mut &[u8], shared_start: u64) -> io::Result<Vec<Family>> {
    let count = number(src)?;
    let mut result = Vec::new();
    let mut names = HashSet::new();
    let mut ranges = Vec::new();
    for _ in 0..count {
        let n = name(src)?;
        if !names.insert(n) {
            return Err(invalid("duplicate TSR family"));
        }
        let expected = wide(src)?;
        let mut family = Family {
            name: n.to_owned(),
            ..Family::default()
        };
        let mut end = 0;
        for _ in 0..number(src)? {
            let b = block(src)?;
            if b.offset < end {
                return Err(invalid("unordered TSR blocks"));
            }
            end = b.end()?;
            ranges.push((b.offset, end));
            family.count += b.pairs as u64;
            family.blocks.push(b);
        }
        if family.count != expected {
            return Err(invalid("incorrect TSR pair count"));
        }
        result.push(family);
    }
    ranges.sort_unstable();
    let mut next = HEADER.len() as u64;
    for (start, end) in ranges {
        if start != next {
            return Err(invalid("missing or overlapping TSR blocks"));
        }
        next = end;
    }
    if next != shared_start || !src.is_empty() {
        return Err(invalid("invalid TSR directory length"));
    }
    Ok(result)
}

fn load(mut file: File, sample: &str, columns: Option<Columns>) -> io::Result<Index> {
    let mut header = [0; 8];
    file.read_exact(&mut header)?;
    if &header != HEADER {
        return Err(invalid("invalid TSR header or unsupported version"));
    }
    let footer = file.seek(SeekFrom::End(-16))?;
    let mut bytes = [0; 16];
    file.read_exact(&mut bytes)?;
    let mut tail = &bytes[..];
    let len = number(&mut tail)? as usize;
    let crc = number(&mut tail)?;
    if tail != END || len > MAX_INDEX || footer < len as u64 + 8 {
        return Err(invalid("invalid TSR footer"));
    }
    let start = footer - len as u64;
    file.seek(SeekFrom::Start(start))?;
    let mut index = vec![0; len];
    file.read_exact(&mut index)?;
    check(&index, crc)?;
    let mut src = &index[..];
    if name(&mut src)? != sample {
        return Err(invalid("TSR sample directory mismatch"));
    }
    let offset = wide(&mut src)?;
    let seq = number(&mut src)?;
    let seq_crc = number(&mut src)?;
    let qual = number(&mut src)?;
    let qual_crc = number(&mut src)?;
    let count = number(&mut src)?;
    let size = seq as u64 + qual as u64;
    if size + 8 * count as u64 > SHARED_LIMIT as u64
        || offset.checked_add(size) != Some(start)
        || (count == 0 && size != 0)
    {
        return Err(invalid("invalid TSR shared size"));
    }
    let mut shared = Shared::default();
    for i in 0..count {
        let s = number(&mut src)?;
        let q = number(&mut src)?;
        if s >= seq
            || q >= qual
            || (i == 0 && (s != 0 || q != 0))
            || shared
                .offsets
                .last()
                .is_some_and(|&(a, b)| s <= a || q <= b)
        {
            return Err(invalid("invalid TSR shared offset"));
        }
        shared.offsets.push((s, q));
    }
    let families = families(&mut src, offset)?;
    if let Some(mode) = columns {
        file.seek(SeekFrom::Start(offset))?;
        shared.data.seq.resize(seq as usize, 0);
        file.read_exact(&mut shared.data.seq)?;
        check(&shared.data.seq, seq_crc)?;
        if mode == Columns::All {
            shared.data.qual.resize(qual as usize, 0);
            file.read_exact(&mut shared.data.qual)?;
            check(&shared.data.qual, qual_crc)?;
        }
    }
    Ok(Index {
        shared_bases: qual as usize,
        shared_decoded: false,
        directory_crc: crc,
        families,
        shared,
        file: Mutex::new(file),
        columns: columns.unwrap_or(Columns::Sequences),
    })
}

pub struct FamilyReader {
    store: Store,
    id: usize,
    current: usize,
    remaining: u32,
    ordinal: u64,
    data: Data,
    seq_pos: usize,
    qual_pos: usize,
    compressed: Vec<u8>,
    decompressor: zstd::bulk::Decompressor<'static>,
}

impl FamilyReader {
    pub fn ordinal(&self) -> u64 {
        self.ordinal
    }

    fn fill(&mut self, b: Block) -> io::Result<()> {
        let all = self.store.0.columns == Columns::All;
        self.data.seq.resize(b.seq as usize, 0);
        let stored = if b.codec == Quality::Raw {
            &mut self.data.qual
        } else {
            &mut self.compressed
        };
        if all {
            stored.resize(b.stored as usize, 0);
        }
        {
            // One file descriptor per sample. Only the block read holds the lock.
            let mut file = self
                .store
                .0
                .file
                .lock()
                .map_err(|_| invalid("TSR reader lock poisoned"))?;
            file.seek(SeekFrom::Start(b.offset))?;
            file.read_exact(&mut self.data.seq)?;
            if all {
                file.read_exact(stored)?;
            }
        }
        check(&self.data.seq, b.seq_crc)?;
        if all {
            check(stored, b.qual_crc)?;
            self.data.qual.resize(b.qual as usize, 0);
            let n = match b.codec {
                Quality::Raw => self.data.qual.len(),
                Quality::Zstd => self
                    .decompressor
                    .decompress_to_buffer(&self.compressed, &mut self.data.qual[..])?,
                Quality::Lz4 => {
                    lz4_flex::block::decompress_into(&self.compressed, &mut self.data.qual)
                        .map_err(|_| invalid("invalid TSR LZ4 block"))?
                }
            };
            if n != b.qual as usize {
                return Err(invalid("incorrect TSR decoded quality length"));
            }
        }
        self.remaining = b.pairs;
        self.seq_pos = 0;
        self.qual_pos = 0;
        self.current += 1;
        Ok(())
    }

    pub fn read_into(&mut self, out: [(&mut Vec<u8>, &mut Vec<u8>); 2]) -> io::Result<bool> {
        if self.remaining == 0 {
            let Some(&b) = self.store.0.families[self.id].blocks.get(self.current) else {
                return Ok(false);
            };
            self.fill(b)?;
        }
        let all = self.store.0.columns == Columns::All;
        let mut seq = &self.data.seq[self.seq_pos..];
        let mut qual = all.then(|| &self.data.qual[self.qual_pos..]);
        if seq.first() == Some(&LINK) {
            take(&mut seq, 1)?;
            let id = number(&mut seq)? as usize;
            let pool = &self.store.0.shared;
            let &(s, q) = pool
                .offsets
                .get(id)
                .ok_or_else(|| invalid("unknown TSR shared ID"))?;
            let (end_s, end_q) = pool
                .offsets
                .get(id + 1)
                .copied()
                .unwrap_or((pool.data.seq.len() as u32, pool.data.qual.len() as u32));
            if self.store.0.shared_decoded {
                let [(r1, q1), (r2, q2)] = out;
                r1.clear();
                r2.clear();
                q1.clear();
                q2.clear();
                r1.extend_from_slice(&pool.data.seq[s as usize..q as usize]);
                r2.extend_from_slice(&pool.data.seq[q as usize..end_s as usize]);
            } else {
                let mut bases = &pool.data.seq[s as usize..end_s as usize];
                let mut qualities = all.then(|| &pool.data.qual[q as usize..end_q as usize]);
                codec::decode(&mut bases, &mut qualities, out)?;
                if !bases.is_empty() || qualities.is_some_and(|q| !q.is_empty()) {
                    return Err(invalid("trailing shared TSR pair data"));
                }
            }
        } else {
            codec::decode(&mut seq, &mut qual, out)?;
        }
        self.remaining -= 1;
        self.ordinal += 1;
        self.seq_pos = self.data.seq.len() - seq.len();
        self.qual_pos = self.data.qual.len() - qual.map_or(0, |q| q.len());
        if self.remaining == 0 && (!seq.is_empty() || qual.is_some_and(|q| !q.is_empty())) {
            return Err(invalid("trailing TSR block data"));
        }
        Ok(true)
    }
}

#[cfg(test)]
mod tests;
