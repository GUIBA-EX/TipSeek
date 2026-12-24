//! A worker owns one sequential spool. Jobs on each worker are always
//! claimed in increasing ordinal order, so replay needs no seeks or locks.
//! Oversize tables and serial annotation use the original file merger.
use super::*;
use std::io::Read;

const LIMIT: usize = 1 << 20;
pub(super) enum Sink {
    Direct(File),
    Pending(PathBuf, Vec<u8>),
}
impl Write for Sink {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        match self {
            Self::Direct(f) => f.write(buf),
            Self::Pending(path, bytes) if buf.len() > LIMIT - bytes.len() => {
                let mut f = File::create(path)?;
                f.write_all(bytes)?;
                *self = Self::Direct(f);
                self.write(buf)
            }
            Self::Pending(_, bytes) => {
                bytes.extend_from_slice(buf);
                Ok(buf.len())
            }
        }
    }
    fn flush(&mut self) -> io::Result<()> {
        match self {
            Self::Direct(f) => f.flush(),
            Self::Pending(..) => Ok(()),
        }
    }
}
impl Sink {
    pub(super) fn reader<'a>(&'a self, path: &Path) -> io::Result<Box<dyn Read + 'a>> {
        match self {
            Self::Direct(_) => Ok(Box::new(File::open(path)?)),
            Self::Pending(_, v) => Ok(Box::new(v.as_slice())),
        }
    }
}
pub(super) fn create(path: PathBuf, spool: bool) -> io::Result<BufWriter<Sink>> {
    Ok(BufWriter::new(if spool {
        Sink::Pending(path, Vec::new())
    } else {
        Sink::Direct(File::create(path)?)
    }))
}
pub(super) type Spool = BufWriter<File>;

pub(super) fn finish<const N: usize>(
    output: &Path,
    spool: Option<&mut Spool>,
    tables: [BufWriter<Sink>; N],
) -> io::Result<()> {
    let mut spool = spool;
    for mut w in tables {
        w.flush()?;
        if let Sink::Pending(path, data) = w.into_inner().map_err(|e| e.into_error())? {
            let rel = path
                .strip_prefix(output)
                .map_err(io::Error::other)?
                .to_str()
                .ok_or_else(|| io::Error::other("invalid table path"))?;
            let file = spool
                .as_deref_mut()
                .ok_or_else(|| io::Error::other("missing table spool"))?;
            let size = u16::try_from(rel.len()).map_err(io::Error::other)?;
            file.write_all(&size.to_le_bytes())?;
            file.write_all(rel.as_bytes())?;
            file.write_all(&(data.len() as u32).to_le_bytes())?;
            file.write_all(&data)?;
        }
    }
    if let Some(file) = spool {
        file.write_all(&0u16.to_le_bytes())?;
    }
    Ok(())
}

pub(super) fn replay(
    file: &mut impl Read,
    mut append: impl FnMut(&Path, &[u8]) -> io::Result<()>,
) -> io::Result<()> {
    let mut data = Vec::new();
    loop {
        let mut size = [0u8; 2];
        file.read_exact(&mut size)?;
        let len = u16::from_le_bytes(size) as usize;
        if len == 0 {
            return Ok(());
        }
        let mut name = vec![0; len];
        file.read_exact(&mut name)?;
        let rel = Path::new(std::str::from_utf8(&name).map_err(io::Error::other)?);
        let mut size = [0u8; 4];
        file.read_exact(&mut size)?;
        let n = u32::from_le_bytes(size) as usize;
        if n > LIMIT
            || !matches!(
                rel.parent().and_then(Path::to_str),
                Some("manifest" | "models")
            )
            || !rel.extension().is_some_and(|e| e == "tsv")
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid table spool record",
            ));
        }
        data.resize(n, 0);
        file.read_exact(&mut data)?;
        append(rel, &data)?;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tests::temporary_test_directory;

    #[test]
    fn spool_separates_jobs_and_preserves_fallback_bytes() {
        let root = temporary_test_directory("job_spool");
        fs::create_dir_all(root.join("manifest")).unwrap();
        let path = root.join("manifest/check.tsv");
        let spool_path = root.join("worker.bin");
        let mut spool = BufWriter::new(File::create(&spool_path).unwrap());
        let mut first = create(path.clone(), true).unwrap();
        first.write_all(b"a\tb\n1\t2\n").unwrap();
        finish(&root, Some(&mut spool), [first]).unwrap();
        assert!(!path.exists());

        let mut second = create(path.clone(), true).unwrap();
        let boundary = vec![b't'; LIMIT];
        second.write_all(&boundary).unwrap();
        second.flush().unwrap();
        assert!(!path.exists());
        second.write_all(b"\n").unwrap();
        second.flush().unwrap();
        let mut read_back = Vec::new();
        second
            .get_ref()
            .reader(&path)
            .unwrap()
            .read_to_end(&mut read_back)
            .unwrap();
        assert_eq!(read_back.len(), LIMIT + 1);
        assert_eq!(&read_back[..LIMIT], boundary);
        assert_eq!(read_back[LIMIT], b'\n');
        finish(&root, Some(&mut spool), [second]).unwrap();
        spool.flush().unwrap();
        drop(spool);
        let data = fs::read(spool_path).unwrap();
        let mut input = data.as_slice();
        let mut calls = 0;
        replay(&mut input, |p, b| {
            calls += 1;
            assert_eq!(p, Path::new("manifest/check.tsv"));
            assert_eq!(b, b"a\tb\n1\t2\n");
            Ok(())
        })
        .unwrap();
        assert_eq!(calls, 1);
        replay(&mut input, |_, _| panic!("large table should spill")).unwrap();
        assert!(input.is_empty());
        for len in 0..data.len() - 2 {
            assert!(replay(&mut &data[..len], |_, _| Ok(())).is_err());
        }
        fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn reject_unexpected_spool_destinations() {
        for name in [
            "../other.tsv",
            "manifest/../x.tsv",
            "models/x.fasta",
            "/abs.tsv",
        ] {
            let mut bytes = (name.len() as u16).to_le_bytes().to_vec();
            bytes.extend(name.as_bytes());
            bytes.extend([0; 6]);
            assert!(replay(&mut bytes.as_slice(), |_, _| panic!("unexpected table")).is_err());
        }
    }
}
