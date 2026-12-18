use super::*;
use std::collections::HashSet;
use std::io::{BufWriter, Write};
use std::path::PathBuf;
use tempfile::NamedTempFile;

#[derive(Clone, Copy, Debug)]
pub struct Options {
    pub quality: Quality,
    /// Zero disables sharing. Never deduplicate different input events.
    pub share_min: usize,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            quality: Quality::Zstd,
            share_min: 9,
        }
    }
}

#[derive(Default)]
struct Pending {
    data: Data,
    pairs: u32,
}

pub struct Writer {
    file: BufWriter<NamedTempFile>,
    path: PathBuf,
    sample: String,
    position: u64,
    families: Vec<Family>,
    pending: Vec<Pending>,
    buffered: usize,
    shared: Shared,
    share_limit: usize,
    options: Options,
    pair: Data,
    compressed: Vec<u8>,
    compressor: zstd::bulk::Compressor<'static>,
}

impl Writer {
    pub fn create(path: &Path, names: &[String], options: Options) -> io::Result<Self> {
        let mut unique = HashSet::new();
        if names.len() > u32::MAX as usize
            || names.iter().any(|n| n.is_empty() || !unique.insert(n))
        {
            return Err(invalid("duplicate or invalid TSR family names"));
        }
        let sample = sample_name(path)?;
        let tmp = tempfile::Builder::new()
            .prefix(PARTIAL)
            .rand_bytes(0)
            .tempfile_in(path.parent().unwrap())?;
        let mut file = BufWriter::with_capacity(256 << 10, tmp);
        file.write_all(HEADER)?;
        Ok(Self {
            file,
            sample,
            path: path.to_owned(),
            position: HEADER.len() as u64,
            families: names
                .iter()
                .map(|n| Family {
                    name: n.clone(),
                    ..Family::default()
                })
                .collect(),
            pending: (0..names.len()).map(|_| Pending::default()).collect(),
            buffered: 0,
            shared: Shared::default(),
            share_limit: SHARED_LIMIT,
            options,
            pair: Data::default(),
            compressed: Vec::new(),
            compressor: zstd::bulk::Compressor::new(1)?,
        })
    }

    /// Call once per matched input pair, with the unique family IDs from HitCollector.
    pub fn push(&mut self, ids: &[u32], pair: [(&[u8], &[u8]); 2]) -> io::Result<()> {
        if ids.is_empty() {
            return Ok(());
        }
        codec::encode(pair, &mut self.pair)?;
        let shared = &mut self.shared;
        let share = self.options.share_min > 0
            && ids.len() >= self.options.share_min
            && shared.data.len() + self.pair.len() + 8 * (shared.offsets.len() + 1)
                <= self.share_limit;
        if share {
            let id = u32::try_from(shared.offsets.len())
                .map_err(|_| invalid("TSR shared ID overflow"))?;
            shared
                .offsets
                .push((shared.data.seq.len() as u32, shared.data.qual.len() as u32));
            shared.data.seq.extend_from_slice(&self.pair.seq);
            shared.data.qual.extend_from_slice(&self.pair.qual);
            self.pair.seq.clear();
            self.pair.seq.push(LINK);
            self.pair.seq.extend_from_slice(&id.to_le_bytes());
            self.pair.qual.clear();
        }
        for &id in ids {
            let i = id as usize;
            let p = self
                .pending
                .get(i)
                .ok_or_else(|| invalid("invalid TSR family ID"))?;
            if p.data.len() + self.pair.len() > MAX_BLOCK {
                self.flush(i)?;
            }
            let p = &mut self.pending[i];
            self.buffered -= p.data.capacity();
            p.data.seq.extend_from_slice(&self.pair.seq);
            p.data.qual.extend_from_slice(&self.pair.qual);
            p.pairs += 1;
            self.buffered += p.data.capacity();
            if p.pairs as usize == MAX_PAIRS {
                self.flush(i)?;
            }
            // Account for allocated capacities, including the shared pool.
            if self.allocated() >= 64 << 20 {
                self.spill()?;
            }
        }
        Ok(())
    }

    fn allocated(&self) -> usize {
        self.buffered + self.shared.data.capacity() + 8 * self.shared.offsets.capacity()
    }

    fn spill(&mut self) -> io::Result<()> {
        let mut order: Vec<_> = self
            .pending
            .iter()
            .enumerate()
            .filter(|(_, p)| p.pairs > 0)
            .map(|(i, p)| (p.data.capacity(), i))
            .collect();
        order.sort_unstable();
        for (_, i) in order.into_iter().rev() {
            self.flush(i)?;
            if self.allocated() <= 32 << 20 {
                break;
            }
        }
        Ok(())
    }

    fn flush(&mut self, i: usize) -> io::Result<()> {
        let p = std::mem::take(&mut self.pending[i]);
        if p.pairs == 0 {
            return Ok(());
        }
        self.buffered -= p.data.capacity();
        let raw = &p.data.qual;
        let mut codec = self.options.quality;
        self.compressed.clear();
        if raw.is_empty() {
            codec = Quality::Raw;
        }
        match codec {
            Quality::Raw => (),
            Quality::Zstd => {
                self.compressed
                    .reserve(zstd::zstd_safe::compress_bound(raw.len()));
                self.compressor
                    .compress_to_buffer(raw, &mut self.compressed)?;
            }
            Quality::Lz4 => {
                self.compressed
                    .resize(lz4_flex::block::get_maximum_output_size(raw.len()), 0);
                let n = lz4_flex::block::compress_into(raw, &mut self.compressed)
                    .map_err(|_| invalid("TSR LZ4 compression failed"))?;
                self.compressed.truncate(n);
            }
        }
        if self.compressed.len() >= raw.len() {
            codec = Quality::Raw;
        }
        let stored = if codec == Quality::Raw {
            raw
        } else {
            &self.compressed
        };
        let block = Block {
            offset: self.position,
            pairs: p.pairs,
            seq: p.data.seq.len() as u32,
            qual: raw.len() as u32,
            stored: stored.len() as u32,
            codec,
            seq_crc: crc32fast::hash(&p.data.seq),
            qual_crc: crc32fast::hash(stored),
        };
        self.file.write_all(&p.data.seq)?;
        self.file.write_all(stored)?;
        self.position = block.end()?;
        self.families[i].count += p.pairs as u64;
        self.families[i].blocks.push(block);
        Ok(())
    }

    pub fn finish(mut self) -> io::Result<()> {
        for i in 0..self.pending.len() {
            self.flush(i)?;
        }
        let index = self.directory()?;
        self.file.write_all(&self.shared.data.seq)?;
        self.file.write_all(&self.shared.data.qual)?;
        self.file.write_all(&index)?;
        self.file.write_all(&(index.len() as u32).to_le_bytes())?;
        self.file
            .write_all(&crc32fast::hash(&index).to_le_bytes())?;
        self.file.write_all(END)?;
        self.file.flush()?;
        let temp = self.file.into_inner().map_err(|e| e.into_error())?;
        // Re-open through the same validation path as Refilter before publishing.
        reader::validate(temp.reopen()?, &self.sample)?;
        temp.persist(self.path).map_err(|e| e.error)?;
        Ok(())
    }

    fn directory(&self) -> io::Result<Vec<u8>> {
        let mut index = Vec::new();
        put_name(&mut index, &self.sample)?;
        index.extend_from_slice(&self.position.to_le_bytes());
        for col in [&self.shared.data.seq, &self.shared.data.qual] {
            put(&mut index, col.len() as u32);
            put(&mut index, crc32fast::hash(col));
        }
        put(&mut index, self.shared.offsets.len() as u32);
        for &(s, q) in &self.shared.offsets {
            put(&mut index, s);
            put(&mut index, q);
        }
        put(&mut index, self.families.len() as u32);
        for family in &self.families {
            put_name(&mut index, &family.name)?;
            index.extend_from_slice(&family.count.to_le_bytes());
            put(&mut index, family.blocks.len() as u32);
            for b in &family.blocks {
                index.extend_from_slice(&b.offset.to_le_bytes());
                for n in [
                    b.pairs,
                    b.seq,
                    b.qual,
                    b.stored,
                    b.codec as u32,
                    b.seq_crc,
                    b.qual_crc,
                ] {
                    put(&mut index, n);
                }
            }
            if index.len() > MAX_INDEX {
                return Err(invalid("TSR directory too large"));
            }
        }
        Ok(index)
    }
}

fn put(buf: &mut Vec<u8>, n: u32) {
    buf.extend_from_slice(&n.to_le_bytes());
}

fn put_name(buf: &mut Vec<u8>, name: &str) -> io::Result<()> {
    let len = u32::try_from(name.len()).map_err(|_| invalid("TSR name too long"))?;
    put(buf, len);
    buf.extend_from_slice(name.as_bytes());
    Ok(())
}
