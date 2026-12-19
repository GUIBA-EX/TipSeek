//! TSA v1. Independent family streams, each bound to its original tree and
//! sample. Blocks contain length-prefixed names and exact (possibly empty) bytes.
use super::*;
const STORE: &str = "annotation_store";
const TREES: [&str; 3] = ["gff3", "raw_miniprot", "raw_exonerate"];
const MAGIC: &[u8; 8] = b"TSA\0\x01\0LE";
const BLOCK: usize = 512 * 1024;
const LIMIT: usize = 256 * 1024 * 1024;
fn bad(msg: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, format!("TSA: {msg}"))
}
fn check(name: &str) -> io::Result<()> {
    if name.is_empty()
        || name.split('/').any(|s| matches!(s, "" | "." | ".."))
        || name.contains(['\\', '\0', '\n', '\r', '\t', ':'])
    {
        return Err(bad("invalid record path"));
    }
    Ok(())
}
fn number(r: &mut impl io::Read) -> io::Result<u32> {
    let mut b = [0; 4];
    r.read_exact(&mut b)?;
    Ok(u32::from_le_bytes(b))
}
fn path(root: &Path, tree: &str, sample: &str, family: &str) -> PathBuf {
    root.join(STORE)
        .join(tree)
        .join(sample)
        .join(format!("{family}.tsa"))
}

struct Archive {
    file: BufWriter<File>,
    block: Vec<u8>,
    digest: crc32fast::Hasher,
    partial: PathBuf,
    dest: PathBuf,
}
impl Archive {
    fn create(dest: PathBuf, id: &str) -> io::Result<Self> {
        fs::create_dir_all(dest.parent().unwrap())?;
        let partial = dest.with_extension("tsa.partial");
        let mut file = BufWriter::new(File::create_new(&partial)?);
        file.write_all(MAGIC)?;
        file.write_all(&crc32fast::hash(id.as_bytes()).to_le_bytes())?;
        Ok(Self {
            file,
            block: Vec::new(),
            digest: crc32fast::Hasher::new(),
            partial,
            dest,
        })
    }
    fn push(&mut self, name: &str, data: &[u8]) -> io::Result<()> {
        check(name)?;
        let n = u16::try_from(name.len()).map_err(|_| bad("long path"))?;
        let size = name.len() + data.len() + 6;
        if size > LIMIT {
            return Err(bad("record exceeds 256 MiB; use files mode"));
        }
        if self.block.len() + size > BLOCK {
            self.flush()?;
        }
        self.block.extend(n.to_le_bytes());
        self.block.extend((data.len() as u32).to_le_bytes());
        self.block.extend(name.as_bytes());
        self.block.extend(data);
        Ok(())
    }
    fn flush(&mut self) -> io::Result<()> {
        if self.block.is_empty() {
            return Ok(());
        }
        let compressed = zstd::bulk::compress(&self.block, 1)?;
        self.digest.update(&self.block);
        self.file
            .write_all(&(self.block.len() as u32).to_le_bytes())?;
        self.file
            .write_all(&(compressed.len() as u32).to_le_bytes())?;
        self.file.write_all(&compressed)?;
        self.block.clear();
        Ok(())
    }
    fn finish(mut self) -> io::Result<()> {
        self.flush()?;
        self.file.write_all(&0u32.to_le_bytes())?;
        self.file.write_all(&self.digest.finalize().to_le_bytes())?;
        self.file.flush()?;
        drop(self.file);
        fs::rename(self.partial, self.dest)
    }
}

pub(super) struct Sink {
    directory: PathBuf,
    archive: Option<Archive>,
}
impl Sink {
    pub(super) fn new(
        root: &Path,
        tree: &str,
        sample: &str,
        family: &str,
        compact: bool,
    ) -> io::Result<Self> {
        let directory = root.join(tree).join(sample).join(family);
        let archive = if compact {
            Some(Archive::create(
                path(root, tree, sample, family),
                &format!("{tree}/{sample}/{family}"),
            )?)
        } else {
            fs::create_dir_all(&directory)?;
            None
        };
        Ok(Self { directory, archive })
    }
    pub(super) fn write(&mut self, name: &str, data: &[u8]) -> io::Result<()> {
        match &mut self.archive {
            Some(a) => a.push(name, data),
            None => fs::write(self.directory.join(name), data),
        }
    }
    pub(super) fn raw(
        &mut self,
        work: &Path,
        id: &str,
        ext: &str,
        result: &AnnotationOutput,
    ) -> io::Result<()> {
        self.write(&format!("{id}.{ext}"), result.stdout())?;
        self.write(&format!("{id}.stderr.txt"), &result.stderr)?;
        if self.archive.is_some() && ext == "vulgar" {
            let dir = work.join(id);
            for p in sorted_directory_paths(&dir)? {
                let name = p
                    .file_name()
                    .unwrap()
                    .to_str()
                    .ok_or_else(|| bad("invalid exonerate filename"))?;
                self.write(&format!("{id}/{name}"), &fs::read(&p)?)?;
            }
            fs::remove_dir_all(dir)?;
        }
        Ok(())
    }
    pub(super) fn finish(self) -> io::Result<()> {
        if let Some(a) = self.archive {
            a.finish()?;
        }
        Ok(())
    }
}

fn visit(
    file: &Path,
    id: &str,
    mut emit: impl FnMut(&str, &[u8]) -> io::Result<()>,
) -> io::Result<()> {
    use io::Read;
    let mut r = BufReader::new(File::open(file)?);
    let mut magic = [0; 8];
    r.read_exact(&mut magic)?;
    if &magic != MAGIC || number(&mut r)? != crc32fast::hash(id.as_bytes()) {
        return Err(bad("invalid header or family"));
    }
    let mut digest = crc32fast::Hasher::new();
    loop {
        let n = number(&mut r)? as usize;
        if n == 0 {
            break;
        }
        let len = number(&mut r)? as usize;
        if n > LIMIT || len > zstd::zstd_safe::compress_bound(n) {
            return Err(bad("invalid block length"));
        }
        let mut compressed = vec![0; len];
        r.read_exact(&mut compressed)?;
        let bytes = zstd::bulk::decompress(&compressed, n)?;
        if bytes.len() != n {
            return Err(bad("short block"));
        }
        digest.update(&bytes);
        let mut data = bytes.as_slice();
        while !data.is_empty() {
            let mut size = [0; 2];
            data.read_exact(&mut size)?;
            let names = u16::from_le_bytes(size) as usize;
            let size = number(&mut data)? as usize;
            if data.len() < names + size {
                return Err(bad("truncated record"));
            }
            let name = std::str::from_utf8(&data[..names]).map_err(|_| bad("invalid name"))?;
            check(name)?;
            emit(name, &data[names..names + size])?;
            data = &data[names + size..];
        }
    }
    if number(&mut r)? != digest.finalize() || !r.fill_buf()?.is_empty() {
        return Err(bad("checksum or trailing data"));
    }
    Ok(())
}

pub(super) struct Alignments {
    family: PathBuf,
    records: Option<HashMap<String, String>>,
    exo: bool,
}
impl Alignments {
    pub(super) fn open(root: &Path, sample: &str, family: &str) -> io::Result<Self> {
        let exo = path(root, "raw_exonerate", sample, family).is_file();
        let tree = if exo { "raw_exonerate" } else { "raw_miniprot" };
        let file = path(root, tree, sample, family);
        let mut records = None;
        if root.join(STORE).exists() {
            let mut map = HashMap::new();
            if file.try_exists()? {
                visit(&file, &format!("{tree}/{sample}/{family}"), |key, data| {
                    if !key.contains('/')
                        && key.ends_with(if exo { ".vulgar" } else { ".gff3" })
                        && map
                            .insert(
                                key.to_owned(),
                                String::from_utf8(data.to_vec())
                                    .map_err(|_| bad("alignment text"))?,
                            )
                            .is_some()
                    {
                        return Err(bad("duplicate alignment"));
                    }
                    Ok(())
                })?;
            }
            records = Some(map);
        }
        Ok(Self {
            family: Path::new(sample).join(family),
            records,
            exo,
        })
    }
    pub(super) fn take(
        &mut self,
        root: &Path,
        id: &str,
    ) -> io::Result<(AnnotationBackend, String)> {
        for (tree, ext, backend) in [
            (
                "raw_miniprot",
                "gff3",
                AnnotationBackend::Miniprot(String::new(), None),
            ),
            ("raw_exonerate", "vulgar", AnnotationBackend::Exonerate),
        ] {
            let name = format!("{id}.{ext}");
            if let Some(records) = &mut self.records {
                if self.exo == (ext == "vulgar") {
                    if let Some(text) = records.remove(&name) {
                        return Ok((backend, text));
                    }
                }
            } else {
                let p = root.join(tree).join(&self.family).join(name);
                if p.is_file() {
                    return Ok((backend, fs::read_to_string(p)?));
                }
            }
        }
        Err(bad(&format!(
            "{}: expected alignment cache missing for {id}",
            self.family.display()
        )))
    }
}

const USAGE: &str = "Usage: tipseek export-annotation --run RUN_DIR -o NEW_DIR [--sample NAME] [--family ID] [--type all|gff3|raw]";

fn copy_tree(src: &Path, dst: &Path) -> io::Result<()> {
    if src.is_symlink() {
        return Err(bad("unexpected link"));
    }
    if src.is_dir() {
        fs::create_dir_all(dst)?;
        for file in sorted_directory_paths(src)? {
            copy_tree(&file, &dst.join(file.file_name().unwrap()))?;
        }
    } else {
        fs::copy(src, dst)?;
    }
    Ok(())
}

pub(super) fn export(args: &[String]) -> io::Result<()> {
    if args == ["--help"] || args == ["-h"] {
        println!("{USAGE}");
        return Ok(());
    }
    let mut opts = HashMap::new();
    for pair in args.chunks(2) {
        if pair.len() != 2
            || !matches!(
                pair[0].as_str(),
                "--run" | "-o" | "--sample" | "--family" | "--type"
            )
            || opts.insert(pair[0].as_str(), pair[1].as_str()).is_some()
        {
            return Err(bad(USAGE));
        }
    }
    let run = Path::new(opts.get("--run").ok_or_else(|| bad(USAGE))?);
    let annotation = if run.join("exon").is_dir() {
        run.join("exon")
    } else {
        run.to_owned()
    };
    let out = Path::new(opts.get("-o").ok_or_else(|| bad(USAGE))?);
    let kind = opts.get("--type").copied().unwrap_or("all");
    if !matches!(kind, "all" | "raw" | "gff3") {
        return Err(bad(USAGE));
    }
    ensure_nonoverlapping_paths(&[run], out)?;
    if out.try_exists()? {
        return Err(bad("export requires a new directory"));
    }
    let parent = out
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    fs::create_dir_all(parent)?;
    let tmp = tempfile::Builder::new()
        .prefix(".tsa-export-")
        .tempdir_in(parent)?;
    let store = annotation.join(STORE);
    let compact = store.try_exists()?;
    let root = if compact { &store } else { &annotation };
    let mut expected = HashSet::new();
    let manifest = annotation.join("manifest/replay.tsv");
    if compact {
        if manifest.with_extension("tsv.partial").try_exists()? {
            return Err(bad("incomplete replay manifest"));
        }
        for row in BufReader::new(File::open(&manifest)?).lines() {
            let row = row?;
            let (_, key) = row
                .split_once('\t')
                .ok_or_else(|| bad("invalid replay manifest"))?;
            if let Some(name) = key.strip_prefix("annotation_store/") {
                expected.insert(name.to_owned());
            } else if !expected.is_empty() {
                break;
            }
        }
    }
    let mut count = 0;
    for tree in TREES {
        let folder = root.join(tree);
        if compact && annotation.join(tree).try_exists()? {
            return Err(bad("mixed storage formats"));
        }
        if !folder.try_exists()? {
            continue;
        }
        for sample_dir in sorted_directory_paths(&folder)? {
            let sample = sample_dir
                .file_name()
                .unwrap()
                .to_str()
                .ok_or_else(|| bad("sample"))?;
            check(sample)?;
            for file in sorted_directory_paths(&sample_dir)? {
                let name = file
                    .file_name()
                    .unwrap()
                    .to_str()
                    .ok_or_else(|| bad("family"))?;
                check(name)?;
                let family = if compact {
                    if !expected.remove(&format!("{tree}/{sample}/{name}")) {
                        return Err(bad("unexpected archive"));
                    }
                    name.strip_suffix(".tsa")
                        .ok_or_else(|| bad("invalid archive name"))?
                } else {
                    name
                };
                check(family)?;
                if opts.get("--family").is_some_and(|x| *x != family)
                    || opts.get("--sample").is_some_and(|x| *x != sample)
                    || (kind != "all" && (kind == "gff3") != (tree == "gff3"))
                {
                    continue;
                }
                let id = format!("{tree}/{sample}/{family}");
                let dest = tmp.path().join(&id);
                if compact {
                    fs::create_dir_all(&dest)?;
                    visit(&file, &id, |key, data| {
                        let p = dest.join(key);
                        if key.contains('/') {
                            fs::create_dir_all(p.parent().unwrap())?;
                        }
                        File::create_new(p)?.write_all(data)
                    })?;
                } else {
                    copy_tree(&file, &dest)?;
                }
                count += 1;
            }
        }
    }
    if !expected.is_empty() {
        return Err(bad("missing archive"));
    }
    if count == 0 {
        return Err(bad("no matching annotations"));
    }
    if out.try_exists()? {
        return Err(bad("export destination already exists"));
    }
    fs::rename(tmp.path(), out)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn blocks_preserve_bytes_and_reject_truncation_and_corruption() {
        let tmp = tempfile::tempdir().unwrap();
        let dest = tmp.path().join("example.tsa");
        let mut a = Archive::create(dest.clone(), "a").unwrap();
        assert!(!dest.exists());
        assert!(a.push("../outside", b"").is_err());
        let data = vec![255; BLOCK + 50];
        a.push("log", b"").unwrap();
        a.push("sub/data", &data).unwrap();
        a.finish().unwrap();
        let mut result = Vec::new();
        visit(&dest, "a", |k, v| {
            result.push((k.to_owned(), v.to_vec()));
            Ok(())
        })
        .unwrap();
        assert_eq!(
            result,
            vec![("log".into(), vec![]), ("sub/data".into(), data)]
        );
        assert!(visit(&dest, "b", |_, _| Ok(())).is_err());
        let mut bytes = fs::read(&dest).unwrap();
        bytes[21] ^= 1;
        fs::write(&dest, &bytes).unwrap();
        assert!(visit(&dest, "a", |_, _| Ok(())).is_err());
        fs::write(&dest, &bytes[..16]).unwrap();
        assert!(visit(&dest, "a", |_, _| Ok(())).is_err());
    }
}
