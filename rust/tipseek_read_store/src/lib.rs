//! TSR v1. A single paired FASTQ store with independently readable family blocks.
//! All offsets and sizes are little-endian. The directory is written last.
use std::io::{self, ErrorKind};
use std::path::Path;

mod codec;
mod keep;
pub use keep::{Keep, Mask, KEEP_FILE};
mod reader;
mod writer;

pub use reader::{Columns, FamilyReader, Store};
pub use writer::{Options, Writer};

pub const FILE_NAME: &str = "reads.tsr";
const PARTIAL: &str = "reads.tsr.partial";
const HEADER: &[u8; 8] = b"TSR\0\x01\x00LE";
const END: &[u8; 8] = b"TSR1_END";
const MAX_INDEX: usize = 128 << 20;
const MAX_BLOCK: usize = 32 << 20;
const MAX_PAIRS: usize = 128;
const SHARED_LIMIT: usize = 12 << 20;
const LINK: u8 = 0x80;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[repr(u8)]
pub enum Quality {
    Raw = 0,
    #[default]
    Zstd = 1,
    Lz4 = 2,
}

fn invalid(msg: &'static str) -> io::Error {
    io::Error::new(ErrorKind::InvalidData, msg)
}

// The sample directory is the parent of filtered_pe. Do not embed absolute paths.
fn sample_name(path: &Path) -> io::Result<String> {
    let parent = path
        .parent()
        .ok_or_else(|| invalid("missing TSR directory"))?;
    let dir = parent.canonicalize()?;
    dir.parent()
        .and_then(Path::file_name)
        .and_then(|n| n.to_str())
        .map(str::to_owned)
        .ok_or_else(|| invalid("missing or non-UTF8 TSR sample name"))
}

#[derive(Default)]
struct Data {
    seq: Vec<u8>,
    qual: Vec<u8>,
}

impl Data {
    fn len(&self) -> usize {
        self.seq.len() + self.qual.len()
    }
    fn capacity(&self) -> usize {
        self.seq.capacity() + self.qual.capacity()
    }
}

#[derive(Clone, Copy)]
struct Block {
    offset: u64,
    pairs: u32,
    seq: u32,
    qual: u32,
    stored: u32,
    codec: Quality,
    seq_crc: u32,
    qual_crc: u32,
}

impl Block {
    fn end(&self) -> io::Result<u64> {
        self.offset
            .checked_add(self.seq as u64 + self.stored as u64)
            .ok_or_else(|| invalid("TSR block offset overflow"))
    }
}

#[derive(Default)]
struct Family {
    name: String,
    count: u64,
    blocks: Vec<Block>,
}

#[derive(Default)]
struct Shared {
    data: Data,
    offsets: Vec<(u32, u32)>,
}

fn take<'a>(src: &mut &'a [u8], size: usize) -> io::Result<&'a [u8]> {
    let (head, tail) = src
        .split_at_checked(size)
        .ok_or_else(|| invalid("truncated TSR data"))?;
    *src = tail;
    Ok(head)
}

fn number(src: &mut &[u8]) -> io::Result<u32> {
    Ok(u32::from_le_bytes(take(src, 4)?.try_into().unwrap()))
}

/// Never fall back to old reads while a TSR file is still being generated.
pub fn present(directory: &Path) -> io::Result<bool> {
    let exists = |name: &str| match directory.join(name).symlink_metadata() {
        Ok(_) => Ok(true),
        Err(e) if e.kind() == ErrorKind::NotFound => Ok(false),
        Err(e) => Err(e),
    };
    if exists(PARTIAL)? {
        return Err(invalid("unfinished TSR write (reads.tsr.partial)"));
    }
    exists(FILE_NAME)
}

/// Reject mixed generations before selecting a reader or replacing output.
pub fn check_directory(directory: &Path) -> io::Result<()> {
    for entry in std::fs::read_dir(directory)? {
        let path = entry?.path();
        let uncompressed = if path.extension().is_some_and(|ext| ext == "gz") {
            path.with_extension("")
        } else {
            path
        };
        let old = matches!(
            uncompressed.extension().and_then(|s| s.to_str()),
            Some("gm2" | "fa" | "fas" | "fasta" | "fq" | "fastq")
        );
        if old {
            return Err(invalid(
                "mixed TSR and legacy read files; use a separate output directory",
            ));
        }
    }
    Ok(())
}
