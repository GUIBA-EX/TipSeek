//! Buffered byte-level FASTA/FASTQ readers shared by TipSeek tools.
//! Text is kept as bytes: sequence tools do not need UTF-8 validation or a
//! temporary `String` for every FASTQ line.
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::path::Path;
use tipseek_gzip::GzipReader;
pub use tipseek_gzip::{gzip_backend_name, READ_BUFFER_SIZE};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum FastxFormat {
    Fasta,
    Fastq,
}

#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub struct FastxRecord {
    /// Includes the leading `>` or `@` exactly as it appeared in the input.
    pub header: Vec<u8>,
    pub sequence: Vec<u8>,
    /// Empty for FASTA records; includes the leading `+` for FASTQ records.
    pub plus: Vec<u8>,
    /// Empty for FASTA records.
    pub quality: Vec<u8>,
}

pub struct FastxReader {
    input: BufReader<Box<dyn Read>>,
    format: FastxFormat,
    pending_header: Option<Vec<u8>>,
    scratch: Vec<u8>,
    finished: bool,
}

fn is_gzip(path: &Path) -> bool {
    path.extension()
        .and_then(|extension| extension.to_str())
        .is_some_and(|extension| extension.eq_ignore_ascii_case("gz"))
}

pub fn open_input(path: &Path) -> io::Result<BufReader<Box<dyn Read>>> {
    let input: Box<dyn Read> = if is_gzip(path) {
        Box::new(GzipReader::open(path)?)
    } else {
        Box::new(File::open(path)?)
    };
    Ok(BufReader::with_capacity(READ_BUFFER_SIZE, input))
}

impl FastxReader {
    pub fn open(path: &Path, format: FastxFormat) -> io::Result<Self> {
        Ok(Self {
            input: open_input(path)?,
            format,
            pending_header: None,
            scratch: Vec::with_capacity(512),
            finished: false,
        })
    }

    fn read_line(&mut self) -> io::Result<Option<Vec<u8>>> {
        self.scratch.clear();
        if self.input.read_until(b'\n', &mut self.scratch)? == 0 {
            return Ok(None);
        }
        while matches!(self.scratch.last(), Some(b'\n' | b'\r')) {
            self.scratch.pop();
        }
        Ok(Some(std::mem::take(&mut self.scratch)))
    }

    pub fn next_record(&mut self) -> io::Result<Option<FastxRecord>> {
        match self.format {
            FastxFormat::Fasta => self.next_fasta(),
            FastxFormat::Fastq => self.next_fastq(),
        }
    }

    fn next_fastq(&mut self) -> io::Result<Option<FastxRecord>> {
        let mut record = FastxRecord::default();
        Ok(self.read_fastq_into(&mut record)?.then_some(record))
    }

    // Use the same validation for owned records and reusable library buffers.
    pub(crate) fn read_fastq_into(&mut self, record: &mut FastxRecord) -> io::Result<bool> {
        debug_assert_eq!(self.format, FastxFormat::Fastq);
        let mut line = |buf: &mut Vec<u8>| -> io::Result<bool> {
            buf.clear();
            let len = self.input.read_until(b'\n', buf)?;
            while matches!(buf.last(), Some(b'\n' | b'\r')) {
                buf.pop();
            }
            Ok(len != 0)
        };
        loop {
            if !line(&mut record.header)? {
                return Ok(false);
            }
            if !record.header.is_empty() {
                break;
            }
        }
        if record.header.first() != Some(&b'@') {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "malformed FASTQ record",
            ));
        }
        if !line(&mut record.sequence)? {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated FASTQ sequence",
            ));
        }
        if !line(&mut record.plus)? {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated FASTQ plus line",
            ));
        }
        if record.plus.first() != Some(&b'+') {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "malformed FASTQ plus line",
            ));
        }
        if !line(&mut record.quality)? {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated FASTQ quality",
            ));
        }
        if record.quality.len() != record.sequence.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "FASTQ sequence and quality lengths differ",
            ));
        }
        Ok(true)
    }

    fn next_fasta(&mut self) -> io::Result<Option<FastxRecord>> {
        if self.finished {
            return Ok(None);
        }
        let header = if let Some(header) = self.pending_header.take() {
            header
        } else {
            loop {
                let Some(line) = self.read_line()? else {
                    self.finished = true;
                    return Ok(None);
                };
                if line.first() == Some(&b'>') {
                    break line;
                }
                if !line.is_empty() {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "FASTA sequence encountered before a header",
                    ));
                }
            }
        };
        let mut sequence = Vec::new();
        loop {
            let Some(line) = self.read_line()? else {
                self.finished = true;
                break;
            };
            if line.first() == Some(&b'>') {
                self.pending_header = Some(line);
                break;
            }
            sequence.extend_from_slice(&line);
        }
        Ok(Some(FastxRecord {
            header,
            sequence,
            plus: Vec::new(),
            quality: Vec::new(),
        }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    #[test]
    fn parses_fastq_bytes_and_crlf() {
        let path = std::env::temp_dir().join(format!("gm2-fastx-{}", std::process::id()));
        let mut file = File::create(&path).unwrap();
        file.write_all(b"@read/1\r\nAcGT\r\n+\r\n!!!!\r\n").unwrap();
        drop(file);
        let mut reader = FastxReader::open(&path, FastxFormat::Fastq).unwrap();
        let record = reader.next_record().unwrap().unwrap();
        assert_eq!(record.header, b"@read/1");
        assert_eq!(record.sequence, b"AcGT");
        assert_eq!(record.quality, b"!!!!");
        assert!(reader.next_record().unwrap().is_none());
        std::fs::remove_file(path).unwrap();
    }

    #[test]
    fn parses_gzip_fastq() {
        use flate2::{write::GzEncoder, Compression};
        let path =
            std::env::temp_dir().join(format!("gm2-fastx-gzip-{}.fq.gz", std::process::id()));
        let file = File::create(&path).unwrap();
        let mut encoder = GzEncoder::new(file, Compression::default());
        encoder.write_all(b"@read\nACGT\n+\n!!!!\n").unwrap();
        encoder.finish().unwrap();
        let mut reader = FastxReader::open(&path, FastxFormat::Fastq).unwrap();
        assert_eq!(reader.next_record().unwrap().unwrap().sequence, b"ACGT");
        std::fs::remove_file(path).unwrap();
    }

    #[test]
    fn parses_multiline_fasta() {
        let path = std::env::temp_dir().join(format!("gm2-fastx-fasta-{}", std::process::id()));
        let mut file = File::create(&path).unwrap();
        file.write_all(b">one\nAC\nGT\n>two\nNN\n").unwrap();
        drop(file);
        let mut reader = FastxReader::open(&path, FastxFormat::Fasta).unwrap();
        assert_eq!(reader.next_record().unwrap().unwrap().sequence, b"ACGT");
        assert_eq!(reader.next_record().unwrap().unwrap().sequence, b"NN");
        assert!(reader.next_record().unwrap().is_none());
        std::fs::remove_file(path).unwrap();
    }

    #[test]
    fn rejects_truncated_and_malformed_fastx_without_panicking() {
        let root = std::env::temp_dir().join(format!(
            "gm2-fastx-invalid-{}_{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        std::fs::create_dir_all(&root).unwrap();
        for (name, format, contents, expected) in [
            (
                "truncated_sequence.fq",
                FastxFormat::Fastq,
                b"@read\n".as_slice(),
                "truncated FASTQ sequence",
            ),
            (
                "bad_plus.fq",
                FastxFormat::Fastq,
                b"@read\nAC\n-\n!!\n".as_slice(),
                "malformed FASTQ plus line",
            ),
            (
                "short_quality.fq",
                FastxFormat::Fastq,
                b"@read\nAC\n+\n!\n".as_slice(),
                "FASTQ sequence and quality lengths differ",
            ),
            (
                "missing_header.fa",
                FastxFormat::Fasta,
                b"ACGT\n".as_slice(),
                "FASTA sequence encountered before a header",
            ),
        ] {
            let path = root.join(name);
            std::fs::write(&path, contents).unwrap();
            let mut reader = FastxReader::open(&path, format).unwrap();
            let error = reader.next_record().unwrap_err();
            assert!(error.to_string().contains(expected), "{error}");
        }
        std::fs::remove_dir_all(root).unwrap();
    }
}
