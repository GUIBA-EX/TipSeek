mod profile;
use ahash::AHashMap;
use gm2_tools::fastx::{FastxFormat, FastxReader};
use profile::{Clock, Stage};
use std::collections::{BTreeMap, HashSet, VecDeque};
use std::env;
use std::ffi::OsStr;
use std::fs::{self, File, OpenOptions};
use std::io::{self, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::process;
use std::sync::{Arc, Mutex};
use std::thread;
use tipseek_read_store::{Columns, FamilyReader, Keep, Mask, Store, FILE_NAME, KEEP_FILE};

#[allow(
    clippy::approx_constant,
    reason = "Keep the historical run-length threshold bit-exact"
)]
const RUN_LEN_CONST: f64 = 0.577_215_664_9_f64 / std::f64::consts::LN_2 - 1.5;
const THR_P95_2T: f64 = 1.96;
const THR_1E5_1T: f64 = 3.74;
const TOLERANCE: f64 = 1e-5;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum FileType {
    Fasta,
    Fastq,
}

impl FileType {
    fn output_ext(self) -> &'static str {
        match self {
            FileType::Fasta => ".fasta",
            FileType::Fastq => ".fq",
        }
    }
}

#[derive(Clone, Default)]
struct Record {
    title: Vec<u8>,
    seq: Vec<u8>,
    qual: Vec<u8>,
}

#[derive(Clone)]
struct Task {
    name: String,
    out_dir: PathBuf,
    ref_path: PathBuf,
    input: Input,
    log_path: Option<PathBuf>,
    min_depth: i64,
    max_depth: i64,
    max_size: i64,
    copy_only: bool,
    keep_temporaries: bool,
    keep_linked_mates: bool,
    kmer_size: usize,
}

#[derive(Default)]
struct Args {
    se_dir: Option<PathBuf>,
    pe_dir: Option<PathBuf>,
    ref_dir: PathBuf,
    out_dir: PathBuf,
    log_file: Option<PathBuf>,
    min_depth: i64,
    max_depth: i64,
    max_size: i64,
    copy_only: bool,
    keep_temporaries: bool,
    keep_linked_mates: bool,
    use_gm2_format: bool,
    write_keep: bool,
    export_keep: Option<PathBuf>,
    kmer_size: usize,
    processes: usize,
}

struct Gm2Reader<R: Read> {
    reader: R,
    read_id: usize,
    suffix: String,
    compressed: Vec<u8>,
}

impl<R: Read> Gm2Reader<R> {
    fn read_into(&mut self, output: &mut Record) -> io::Result<bool> {
        loop {
            let mut header = [0_u8; 6];
            let mut read_bytes = 0;

            while read_bytes < header.len() {
                let n = self.reader.read(&mut header[read_bytes..])?;
                if n == 0 {
                    if read_bytes == 0 {
                        return Ok(false);
                    }

                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "truncated GM2 header",
                    ));
                }

                read_bytes += n;
            }

            let (rec_len, has_phr, seq_len) = parse_gm2_header(header);

            if rec_len == 0 {
                continue;
            }
            resize_buffer(&mut self.compressed, rec_len);
            self.reader.read_exact(&mut self.compressed)?;
            if seq_len == 0 {
                continue;
            }
            parse_gm2_record(&self.compressed, has_phr, seq_len, output)?;
            self.read_id += 1;
            return Ok(true);
        }
    }
}

// Do not let a single oversized record pin megabytes for an entire family.
fn resize_buffer(buf: &mut Vec<u8>, len: usize) {
    if buf.capacity() > 1024 * 1024 && len < buf.capacity() / 4 {
        *buf = Vec::new();
    }
    buf.resize(len, 0);
}

fn parse_gm2_header(header: [u8; 6]) -> (usize, bool, usize) {
    let rec_len = ((header[0] as usize) << 16) | ((header[1] as usize) << 8) | header[2] as usize;
    let has_phr = (header[3] & 0x80) != 0;
    let seq_len =
        (((header[3] & 0x7f) as usize) << 16) | ((header[4] as usize) << 8) | header[5] as usize;
    (rec_len, has_phr, seq_len)
}

enum RecordReader {
    Text(FastxReader),
    Gm2(Gm2Reader<BufReader<File>>),
}

impl RecordReader {
    fn from_path(
        path: &Path,
        file_type: FileType,
        gm2_format: bool,
        suffix: String,
    ) -> io::Result<Self> {
        if gm2_format {
            return Ok(RecordReader::Gm2(Gm2Reader {
                reader: BufReader::with_capacity(1024 * 1024, File::open(path)?),
                read_id: 0,
                compressed: Vec::new(),
                suffix,
            }));
        }
        let format = match file_type {
            FileType::Fasta => FastxFormat::Fasta,
            FileType::Fastq => FastxFormat::Fastq,
        };
        Ok(RecordReader::Text(FastxReader::open(path, format)?))
    }

    fn read_into(&mut self, output: &mut Record) -> io::Result<bool> {
        match self {
            Self::Gm2(reader) => reader.read_into(output),
            Self::Text(reader) => {
                let Some(record) = reader.next_record()? else {
                    return Ok(false);
                };
                output.title.clear();
                output
                    .title
                    .extend_from_slice(record.header.get(1..).unwrap_or_default());
                output.seq = record.sequence;
                output.qual = record.quality;
                Ok(true)
            }
        }
    }

    fn write_current(
        &self,
        record: &mut Record,
        out: &mut impl Write,
        file_type: FileType,
    ) -> Result<(), String> {
        if let Self::Gm2(reader) = self {
            // IDs count decoded records, including those rejected by the filter.
            record.title.clear();
            write!(
                &mut record.title,
                "read_{}{}",
                reader.read_id, reader.suffix
            )
            .map_err(|e| e.to_string())?;
        }
        write_record(out, record, file_type)
    }

    fn next_record(&mut self) -> io::Result<Option<Record>> {
        let mut record = Record::default();
        Ok(self.read_into(&mut record)?.then_some(record))
    }
}

fn parse_gm2_record(
    record: &[u8],
    has_phr: bool,
    seq_len: usize,
    output: &mut Record,
) -> io::Result<()> {
    let mut i = 0_usize;
    let mut j = 0_usize;
    let mut last_chunk = 0_u8;
    let seq = &mut output.seq;
    resize_buffer(seq, seq_len);

    while i < seq_len {
        if j >= record.len() {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated GM2 sequence",
            ));
        }

        let delta = record[j] & 0x7f;
        let chunk = delta ^ last_chunk;
        let rep_num = ((chunk >> 5) & 3) as usize + 1;

        for k in 0..rep_num {
            if i + k < seq_len {
                seq[i + k] = (chunk & 31) + 64;
            }
        }

        i += rep_num;
        last_chunk = chunk;

        if record[j] >> 7 != 0 {
            let chunk = delta ^ last_chunk;
            let rep_num = ((chunk >> 5) & 3) as usize + 1;

            for k in 0..rep_num {
                if i + k < seq_len {
                    seq[i + k] = (chunk & 31) + 64;
                }
            }

            i += rep_num;
            last_chunk = chunk;
        }

        j += 1;
    }

    if !has_phr {
        resize_buffer(&mut output.qual, 0);
        return Ok(());
    }

    i = 0;
    let qual = &mut output.qual;
    resize_buffer(qual, seq_len);

    while i < seq_len {
        if j >= record.len() {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated GM2 quality",
            ));
        }

        let chunk = record[j];

        if chunk & 0x80 != 0 {
            if j + 1 >= record.len() {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "truncated GM2 quality run",
                ));
            }

            let chunk2 = record[j + 1];
            let rep_num = ((chunk & 0x7f) | (chunk2 & 0x80)) as usize + 1;

            for k in 0..rep_num {
                if i + k < seq_len {
                    qual[i + k] = chunk2 & 0x7f;
                }
            }

            i += rep_num;
            j += 2;
        } else {
            qual[i] = chunk;
            i += 1;
            j += 1;
        }
    }

    Ok(())
}

fn main() {
    profile::init();
    if let Err(error) = real_main() {
        eprintln!("Error: {error}");
        process::exit(1);
    }
    profile::report();
}

fn real_main() -> Result<(), String> {
    let args = parse_args(env::args().skip(1).collect())?;
    let store = input_store(&args)?;
    if let Some(path) = &args.export_keep {
        let source = store.ok_or("FASTQ export requires reads.tsr in -qd")?;
        return Keep::open(source, path)
            .and_then(|k| k.export(&args.out_dir))
            .map_err(|e| e.to_string());
    }
    let ref_dict = get_ref_dict(&args.ref_dir)?;
    let read_dict = inputs(&args, &ref_dict, store.as_ref())?;
    fs::create_dir_all(&args.out_dir).map_err(|e| e.to_string())?;
    let keep = if args.write_keep {
        let source = store.ok_or("--write-keep requires reads.tsr in -qd")?;
        tipseek_read_store::check_directory(&args.out_dir).map_err(|e| e.to_string())?;
        Some(Mutex::new(Keep::new(source, args.keep_linked_mates)))
    } else {
        if args.out_dir.join(KEEP_FILE).symlink_metadata().is_ok() {
            return Err("reads.keep already exists. Use a separate FASTQ output directory".into());
        }
        fs::create_dir_all(args.out_dir.join("large_files")).map_err(|e| e.to_string())?;
        None
    };
    run(&args, read_dict, ref_dict, keep.as_ref())?;
    if let Some(keep) = keep {
        keep.into_inner()
            .map_err(|_| "TSR mask lock poisoned")?
            .save(&args.out_dir)
            .map_err(|e| e.to_string())?;
    }
    Ok(())
}

// 参数先验明白，目录、深度和线程数都别让脏值混进来。
fn parse_args(argv: Vec<String>) -> Result<Args, String> {
    if argv.iter().any(|arg| arg == "-h" || arg == "--help") {
        print_help();
        process::exit(0);
    }

    let mut args = Args {
        min_depth: 50,
        max_depth: 768,
        max_size: 6,
        kmer_size: 31,
        processes: 1,
        ..Args::default()
    };

    let mut i = 0_usize;

    while i < argv.len() {
        let key = &argv[i];

        match key.as_str() {
            "-qs" | "--se-dir" => args.se_dir = Some(next_path(&argv, &mut i, key)?),
            "-qd" | "--pe-dir" => args.pe_dir = Some(next_path(&argv, &mut i, key)?),
            "-r" | "--ref-dir" => args.ref_dir = next_path(&argv, &mut i, key)?,
            "-o" | "--out-dir" => args.out_dir = next_path(&argv, &mut i, key)?,
            "--log-file" => args.log_file = Some(next_path(&argv, &mut i, key)?),
            "--min-depth" => args.min_depth = next_parse(&argv, &mut i, key)?,
            "--max-depth" => args.max_depth = next_parse(&argv, &mut i, key)?,
            "--max-size" => args.max_size = next_parse(&argv, &mut i, key)?,
            "--copy-only" => args.copy_only = true,
            "--write-keep" => args.write_keep = true,
            "--export-keep" => args.export_keep = Some(next_path(&argv, &mut i, key)?),
            "--keep-temporaries" => args.keep_temporaries = true,
            "--keep-linked-mates" => args.keep_linked_mates = true,
            "--use-gm2-format" => args.use_gm2_format = true,
            "-kf" | "--kmer-size" => args.kmer_size = next_parse(&argv, &mut i, key)?,
            "-p" | "--processes" => args.processes = next_parse(&argv, &mut i, key)?,
            _ => return Err(format!("unknown argument {key}")),
        }

        i += 1;
    }

    if args.se_dir.is_some() == args.pe_dir.is_some() {
        return Err("exactly one of --se-dir or --pe-dir is required".to_string());
    }

    if (args.export_keep.is_some() || args.write_keep)
        && (args.se_dir.is_some()
            || args.copy_only
            || args.keep_temporaries
            || (args.write_keep && args.export_keep.is_some()))
    {
        return Err("TSR selection requires -qd and one of --write-keep or --export-keep, without --copy-only or --keep-temporaries".into());
    }
    if args.ref_dir.as_os_str().is_empty() && args.export_keep.is_none() {
        return Err("--ref-dir is required".to_string());
    }

    if args.out_dir.as_os_str().is_empty() {
        return Err("--out-dir is required".to_string());
    }

    if args.kmer_size == 0 {
        return Err("--kmer-size must be positive".to_string());
    }

    if args.min_depth < 0 {
        return Err("--min-depth must be zero or positive".to_string());
    }

    if args.max_depth <= 0 {
        return Err("--max-depth must be positive".to_string());
    }

    if args.max_size <= 0 {
        return Err("--max-size must be positive".to_string());
    }

    if args.processes == 0 {
        return Err("--processes must be positive".to_string());
    }

    Ok(args)
}

fn next_path(argv: &[String], i: &mut usize, key: &str) -> Result<PathBuf, String> {
    *i += 1;
    argv.get(*i)
        .map(PathBuf::from)
        .ok_or_else(|| format!("{key} requires a value"))
}

fn next_parse<T: std::str::FromStr>(
    argv: &[String],
    i: &mut usize,
    key: &str,
) -> Result<T, String> {
    *i += 1;
    argv.get(*i)
        .ok_or_else(|| format!("{key} requires a value"))?
        .parse()
        .map_err(|_| format!("{key} has an invalid value"))
}

fn print_help() {
    println!(
        "usage: main_refilter_new -r REF_DIR -o OUT_DIR (-qs SE_DIR | -qd PE_DIR) [options]\n\
\n\
An improved NGS filtering gadget based on k-mers.\n\
\n\
options:\n\
  -qs, --se-dir DIR              Directory with single-read sequencing data\n\
  -qd, --pe-dir DIR              Directory with paired-end sequencing data\n\
  -r, --ref-dir DIR              Directory with reference sequences\n\
  -o, --out-dir DIR              Output directory\n\
  --log-file FILE                Log file\n\
  --min-depth INT                Min allowed coverage (default: 50)\n\
  --max-depth INT                Max allowed coverage (default: 768)\n\
  --max-size INT                 Max allowed size in million bases (default: 6)\n\
  --write-keep                   Store TSR filter decisions in reads.keep instead of FASTQ\n\
  --export-keep PATH             Export filtered TSR reads from PATH to an empty -o directory\n\
  --copy-only                    Interleave paired reads without filtering\n\
  --keep-temporaries             Keep temporary files\n\
  --keep-linked-mates            Keep both paired mates when either mate passes filtering\n\
  --use-gm2-format               Read GM2 files (reads.tsr is detected automatically in -qd)\n\
  -kf, --kmer-size INT           K-mer size (default: 31)\n\
  -p, --processes INT            Number of parallel worker threads (default: 1)"
    );
}

// 只按支持的序列后缀收文件，旁的杂物一律不掺和。
fn get_file_type(path: &Path) -> Option<FileType> {
    match path.extension().and_then(OsStr::to_str) {
        Some("fa" | "fas" | "fasta") => Some(FileType::Fasta),
        Some("fq" | "fastq" | "gm2") => Some(FileType::Fastq),
        _ => None,
    }
}

#[derive(Clone)]
enum Input {
    Files(Vec<PathBuf>),
    Tsr(Store, usize),
}

impl Input {
    fn file_type(&self) -> Result<FileType, String> {
        match self {
            Self::Tsr(..) => Ok(FileType::Fastq),
            Self::Files(paths) => paths
                .first()
                .and_then(|p| get_file_type(p))
                .ok_or_else(|| format!("Invalid input files: {paths:?}")),
        }
    }
    fn mates(&self) -> usize {
        match self {
            Self::Tsr(..) => 2,
            Self::Files(paths) => paths.len(),
        }
    }
    fn open(&self, format: FileType) -> Result<LinkedReader, String> {
        match self {
            Self::Files(paths) => Ok(LinkedReader::Files(make_readers(paths, format)?)),
            Self::Tsr(store, id) => store
                .family(*id)
                .map(|r| LinkedReader::Tsr(Box::new(r)))
                .map_err(|e| e.to_string()),
        }
    }
}

fn input_store(args: &Args) -> Result<Option<Store>, String> {
    let directory = args.pe_dir.as_ref().or(args.se_dir.as_ref()).unwrap();
    if !tipseek_read_store::present(directory).map_err(|e| e.to_string())? {
        return Ok(None);
    }
    if args.pe_dir.is_none() {
        return Err("reads.tsr requires paired input (-qd)".into());
    }
    tipseek_read_store::check_directory(directory).map_err(|e| e.to_string())?;
    let columns = if args.write_keep {
        Columns::Sequences
    } else {
        Columns::All
    };
    let path = directory.join(FILE_NAME);
    Store::open(&path, columns)
        .map(Some)
        .map_err(|e| format!("{}: {e}", path.display()))
}

fn inputs(
    args: &Args,
    refs: &BTreeMap<String, PathBuf>,
    store: Option<&Store>,
) -> Result<BTreeMap<String, Input>, String> {
    let Some(store) = store else {
        return Ok(get_read_dict(
            args.se_dir.as_deref(),
            args.pe_dir.as_deref(),
            args.use_gm2_format,
        )?
        .into_iter()
        .map(|(name, files)| (name, Input::Files(files)))
        .collect());
    };
    if store.families().count() != refs.len() {
        return Err("TSR reference family count mismatch".into());
    }
    let mut groups = BTreeMap::new();
    for (id, (name, count)) in store.families().enumerate() {
        if !refs.contains_key(name) {
            return Err(format!("TSR reference family mismatch: {name}"));
        }
        if count > 0 {
            groups.insert(name.to_string(), Input::Tsr(store.clone(), id));
        }
    }
    Ok(groups)
}

fn get_read_dict(
    se_dir: Option<&Path>,
    pe_dir: Option<&Path>,
    use_compressed: bool,
) -> Result<BTreeMap<String, Vec<PathBuf>>, String> {
    // 按 locus 名把一对儿 reads 归堆，后面才能一位点一位点地复筛。
    let mut read_dict = BTreeMap::new();

    if let Some(dir) = se_dir {
        if !dir.is_dir() {
            return Err("Argument --se-dir does not refer to a directory.".to_string());
        }

        for entry in fs::read_dir(dir).map_err(|e| e.to_string())? {
            let entry = entry.map_err(|e| e.to_string())?;
            let path = entry.path();

            if !path.is_file() || get_file_type(&path).is_none() {
                continue;
            }

            if !use_compressed && path.extension() == Some(OsStr::new("gm2")) {
                continue;
            }

            let basename = path
                .file_stem()
                .and_then(OsStr::to_str)
                .unwrap_or_default()
                .to_string();
            insert_read_group(&mut read_dict, basename, vec![path])?;
        }
    }

    if let Some(dir) = pe_dir {
        if !dir.is_dir() {
            return Err("Argument --pe-dir does not refer to a directory.".to_string());
        }

        for entry in fs::read_dir(dir).map_err(|e| e.to_string())? {
            let entry = entry.map_err(|e| e.to_string())?;
            let path = entry.path();

            if !path.is_file() || get_file_type(&path).is_none() {
                continue;
            }

            if !use_compressed && path.extension() == Some(OsStr::new("gm2")) {
                continue;
            }

            let basename = path.file_stem().and_then(OsStr::to_str).unwrap_or_default();

            if !basename.ends_with("_1") {
                continue;
            }

            let gene_name = basename.trim_end_matches("_1").to_string();
            let ext = path.extension().and_then(OsStr::to_str).unwrap_or_default();
            let mate2 = dir.join(format!("{gene_name}_2.{ext}"));
            let paths = if mate2.is_file() {
                vec![path, mate2]
            } else {
                vec![path]
            };
            insert_read_group(&mut read_dict, gene_name, paths)?;
        }
    }

    Ok(read_dict)
}

// 同名普通 read 和 GM2 同时在场时，优先 GM2，别重复算两份。
fn insert_read_group(
    read_dict: &mut BTreeMap<String, Vec<PathBuf>>,
    name: String,
    paths: Vec<PathBuf>,
) -> Result<(), String> {
    if let Some(existing) = read_dict.get(&name) {
        let existing_is_gm2 = existing
            .first()
            .and_then(|p| p.extension())
            .is_some_and(|ext| ext == "gm2");
        let new_is_gm2 = paths
            .first()
            .and_then(|p| p.extension())
            .is_some_and(|ext| ext == "gm2");

        if existing_is_gm2 {
            return Ok(());
        }

        if !new_is_gm2 {
            return Err(format!("Duplicate read group name {name}."));
        }
    }

    read_dict.insert(name, paths);
    Ok(())
}

// 参考和 reads 都用同一个 locus 名对号，撞名就立刻报出来。
fn get_ref_dict(ref_dir: &Path) -> Result<BTreeMap<String, PathBuf>, String> {
    let mut ref_dict = BTreeMap::new();

    for entry in fs::read_dir(ref_dir).map_err(|e| e.to_string())? {
        let entry = entry.map_err(|e| e.to_string())?;
        let path = entry.path();

        if !path.is_file() || get_file_type(&path).is_none() {
            continue;
        }

        let basename = path
            .file_stem()
            .and_then(OsStr::to_str)
            .unwrap_or_default()
            .to_string();

        if ref_dict.insert(basename.clone(), path).is_some() {
            return Err(format!("Duplicate reference sequence name {basename}."));
        }
    }

    Ok(ref_dict)
}

fn run(
    args: &Args,
    mut read_dict: BTreeMap<String, Input>,
    ref_dict: BTreeMap<String, PathBuf>,
    keep: Option<&Mutex<Keep>>,
) -> Result<(), String> {
    // 任务队列按 locus 排好；线程再多也只从这儿领活，省得撞车。
    let mut tasks = VecDeque::new();

    for (name, ref_path) in ref_dict {
        let Some(input) = read_dict.remove(&name) else {
            print_log(
                args.log_file.as_deref(),
                &format!("No reads for gene {name}."),
            )?;
            continue;
        };

        tasks.push_back(Task {
            name,
            out_dir: args.out_dir.clone(),
            ref_path,
            input,
            log_path: args.log_file.clone(),
            min_depth: args.min_depth,
            max_depth: args.max_depth,
            max_size: args.max_size,
            copy_only: args.copy_only,
            keep_temporaries: args.keep_temporaries,
            keep_linked_mates: args.keep_linked_mates,
            kmer_size: args.kmer_size,
        });
    }

    if tasks.is_empty() {
        print_log(
            args.log_file.as_deref(),
            "No genes with matching reads and references.",
        )?;
        return Ok(());
    }

    let processes = args.processes.min(tasks.len());

    if processes > 1 {
        let queue = Arc::new(Mutex::new(tasks));
        let errors = Arc::new(Mutex::new(Vec::new()));

        thread::scope(|scope| {
            for _ in 0..processes {
                let queue = Arc::clone(&queue);
                let errors = Arc::clone(&errors);

                scope.spawn(move || loop {
                    let task = {
                        match queue.lock() {
                            Ok(mut queue) => queue.pop_front(),
                            Err(_) => {
                                if let Ok(mut errors) = errors.lock() {
                                    errors.push("task queue lock was poisoned".to_string());
                                }
                                None
                            }
                        }
                    };

                    let Some(task) = task else {
                        break;
                    };

                    if let Err(error) = filter_gene(task, keep) {
                        if let Ok(mut errors) = errors.lock() {
                            errors.push(error);
                        }
                    }
                });
            }
        });

        let errors = errors
            .lock()
            .map_err(|_| "error list poisoned".to_string())?;

        if let Some(error) = errors.first() {
            return Err(error.clone());
        }
    } else {
        for task in tasks {
            filter_gene(task, keep)?;
        }
    }

    if keep.is_none() && !args.keep_temporaries {
        let _ = fs::remove_dir(args.out_dir.join("large_files"));
    }

    Ok(())
}

fn filter_gene(task: Task, keep: Option<&Mutex<Keep>>) -> Result<(), String> {
    // 先用连续命中段筛掉明显跑偏的 reads，再按深度做第二道把关。
    let file_type = task.input.file_type()?;

    if task.copy_only {
        print_log(
            task.log_path.as_deref(),
            &format!("Writing reads for gene {}.", task.name),
        )?;
        let mut clock = Clock::new();
        copy_reads(&task, file_type)?;
        clock.finish(Stage::Copy);
        return Ok(());
    }

    print_log(
        task.log_path.as_deref(),
        &format!("Filtering gene {}.", task.name),
    )?;
    let mut clock = Clock::new();
    let (ref_set, effective_len) = load_reference(&task.ref_path, task.kmer_size)?;

    clock.finish(Stage::Reference);
    if effective_len == 0.0 {
        print_log(
            task.log_path.as_deref(),
            &format!("Gene {} has no valid reference.", task.name),
        )?;
        return Ok(());
    }

    let run_kmer = std::cmp::max(task.kmer_size / 2, task.kmer_size.saturating_sub(13)) | 1;
    let (candidate, total_length) = run_length_filter(
        &task,
        &ref_set,
        file_type,
        run_kmer,
        keep.is_some(),
        &mut clock,
    )?;
    if let Some(mask) = kmer_filter(
        &task,
        &ref_set,
        effective_len,
        candidate,
        file_type,
        total_length,
        &mut clock,
    )? {
        let Input::Tsr(_, id) = task.input else {
            return Err("bitmap requires TSR input".into());
        };
        keep.ok_or("missing TSR selection")?
            .lock()
            .map_err(|_| "TSR mask lock poisoned")?
            .insert(id, mask)
            .map_err(|e| e.to_string())?;
    }
    Ok(())
}

// 日志既能写文件也能打屏幕，出毛病时好找线索。
fn print_log(log_path: Option<&Path>, message: &str) -> Result<(), String> {
    if let Some(path) = log_path {
        let mut out = OpenOptions::new()
            .create(true)
            .append(true)
            .open(path)
            .map_err(|e| e.to_string())?;
        writeln!(out, "{message}").map_err(|e| e.to_string())?;
    }

    println!("{message}");
    Ok(())
}

fn load_reference(ref_path: &Path, kmer_size: usize) -> Result<(HashSet<Vec<u8>>, f64), String> {
    // N 这种含糊碱基把窗口截开，硬拼 k-mer 容易整出假命中。
    let mut reader = RecordReader::from_path(ref_path, FileType::Fasta, false, String::new())
        .map_err(|e| e.to_string())?;
    let mut ref_set = HashSet::new();

    while let Some(record) = reader.next_record().map_err(|e| e.to_string())? {
        if record.seq.len() >= kmer_size {
            ref_set.insert(record.seq);
        }
    }

    if ref_set.is_empty() {
        return Ok((ref_set, 0.0));
    }

    let max_len = ref_set.iter().map(|seq| seq.len()).max().unwrap_or(0) as f64;
    let effective_len = (max_len * ((ref_set.len() as f64).log10() + 1.0)).trunc();
    Ok((ref_set, effective_len))
}

const INVALID_BASE_CODE: u8 = u8::MAX;

const fn build_base_code_table() -> [u8; 256] {
    let mut table = [INVALID_BASE_CODE; 256];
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

const BASE_CODE_TABLE: [u8; 256] = build_base_code_table();

#[inline(always)]
fn base_code(base: u8) -> Option<u8> {
    match BASE_CODE_TABLE[base as usize] {
        INVALID_BASE_CODE => None,
        code => Some(code),
    }
}

// Refilter 必须保留正、反链的不同方向标记，故不能把反向互补的 key
// canonicalize 成同一个 key；这里只复用 MainFilter 的紧凑滚动编码策略。
// Two orientation bits per exact key. At k=11 this takes 1 MiB.
struct PackedDirections(Vec<u8>);

impl PackedDirections {
    fn insert(&mut self, key: u64, dir: u8) {
        self.0[(key >> 2) as usize] |= dir << (2 * (key & 3));
    }
    fn get(&self, key: u64) -> u8 {
        (self.0[(key >> 2) as usize] >> (2 * (key & 3))) & 3
    }
}

enum KmerDict {
    Packed(PackedDirections),
    Short(AHashMap<u64, u8>),
    Medium(AHashMap<u128, u8>),
    Long(AHashMap<Vec<u8>, u8>),
}

impl KmerDict {
    fn new(kmer_size: usize) -> Self {
        match kmer_size {
            1..=11 => Self::Packed(PackedDirections(vec![0; 1 << (2 * kmer_size - 2)])),
            12..=32 => Self::Short(AHashMap::new()),
            33..=64 => Self::Medium(AHashMap::new()),
            _ => Self::Long(AHashMap::new()),
        }
    }

    fn insert_reference(&mut self, sequence: &[u8], k: usize) {
        match self {
            Self::Packed(table) => short_reference_pairs(sequence, k, |key, rc| {
                table.insert(key, 1);
                table.insert(rc, 2);
            }),
            Self::Short(map) => short_reference_pairs(sequence, k, |key, rc| {
                *map.entry(key).or_insert(0) |= 1;
                *map.entry(rc).or_insert(0) |= 2;
            }),
            Self::Medium(map) => insert_medium_kmers(map, sequence, k),
            Self::Long(map) => {
                insert_long_kmers(map, sequence, k, 1);
                insert_long_kmers(map, &reverse_complement(sequence), k, 2);
            }
        }
    }

    // 与旧 translate_fwd() 一致：read 中任一含糊碱基都会使整条 read 无 k-mer。
    fn is_valid_read(read: &[u8], kmer_size: usize) -> bool {
        read.len() >= kmer_size && read.iter().all(|&base| base_code(base).is_some())
    }

    // 调用方已经检查过长度与碱基合法性时，跳过第二次全 read 验证。
    fn for_each_valid_read_orientation(
        &self,
        read: &[u8],
        kmer_size: usize,
        mut visit: impl FnMut(u8),
    ) {
        match self {
            Self::Packed(table) => scan_short_kmers(read, kmer_size, |key| visit(table.get(key))),
            Self::Short(map) => scan_short_kmers(read, kmer_size, |key| {
                visit(map.get(&key).copied().unwrap_or(0))
            }),
            Self::Medium(map) => scan_medium_kmers(read, kmer_size, |key| {
                visit(map.get(&key).copied().unwrap_or(0))
            }),
            Self::Long(map) => scan_long_kmers(read, kmer_size, |key| {
                visit(map.get(key).copied().unwrap_or(0))
            }),
        }
    }

    fn read_has_hit(&self, read: &[u8], kmer_size: usize) -> bool {
        if !Self::is_valid_read(read, kmer_size) {
            return false;
        }
        match self {
            Self::Packed(table) => any_short_kmer(read, kmer_size, |key| table.get(key) != 0),
            Self::Short(map) => any_short_kmer(read, kmer_size, |key| map.contains_key(&key)),
            Self::Medium(map) => any_medium_kmer(read, kmer_size, |key| map.contains_key(&key)),
            Self::Long(map) => any_long_kmer(read, kmer_size, |key| map.contains_key(key)),
        }
    }
}

#[inline]
fn short_mask(kmer_size: usize) -> u64 {
    if kmer_size == 32 {
        u64::MAX
    } else {
        (1_u64 << (kmer_size * 2)) - 1
    }
}

#[inline]
fn medium_mask(kmer_size: usize) -> u128 {
    if kmer_size == 64 {
        u128::MAX
    } else {
        (1_u128 << (kmer_size * 2)) - 1
    }
}

fn short_reference_pairs(sequence: &[u8], k: usize, mut visit: impl FnMut(u64, u64)) {
    let mask = short_mask(k);
    let mut key = 0_u64;
    let mut rc = 0_u64;
    let shift = 2 * (k - 1);
    let mut valid = 0_usize;
    for &base in sequence {
        if let Some(code) = base_code(base) {
            key = ((key << 2) | code as u64) & mask;
            rc = (rc >> 2) | (((3 - code) as u64) << shift);
            valid += 1;
            if valid >= k {
                visit(key, rc);
            }
        } else {
            key = 0;
            rc = 0;
            valid = 0;
        }
    }
}

fn insert_medium_kmers(map: &mut AHashMap<u128, u8>, sequence: &[u8], k: usize) {
    let mask = medium_mask(k);
    let mut key = 0_u128;
    let mut rc = 0_u128;
    let shift = 2 * (k - 1);
    let mut valid = 0_usize;
    for &base in sequence {
        if let Some(code) = base_code(base) {
            key = ((key << 2) | code as u128) & mask;
            rc = (rc >> 2) | (((3 - code) as u128) << shift);
            valid += 1;
            if valid >= k {
                *map.entry(key).or_insert(0) |= 1;
                *map.entry(rc).or_insert(0) |= 2;
            }
        } else {
            key = 0;
            rc = 0;
            valid = 0;
        }
    }
}

fn insert_long_kmers(map: &mut AHashMap<Vec<u8>, u8>, sequence: &[u8], k: usize, orient: u8) {
    let mut run = Vec::new();
    for &base in sequence {
        if let Some(code) = base_code(base) {
            run.push(code);
        } else {
            for window in run.windows(k) {
                *map.entry(window.to_vec()).or_insert(0) |= orient;
            }
            run.clear();
        }
    }
    for window in run.windows(k) {
        *map.entry(window.to_vec()).or_insert(0) |= orient;
    }
}

fn scan_short_kmers(read: &[u8], k: usize, mut visit: impl FnMut(u64)) {
    let mask = short_mask(k);
    let mut key = 0_u64;
    for &base in &read[..k] {
        key = (key << 2) | base_code(base).unwrap() as u64;
    }
    visit(key);
    for &base in &read[k..] {
        key = ((key << 2) | base_code(base).unwrap() as u64) & mask;
        visit(key);
    }
}

fn scan_medium_kmers(read: &[u8], k: usize, mut visit: impl FnMut(u128)) {
    let mask = medium_mask(k);
    let mut key = 0_u128;
    for &base in &read[..k] {
        key = (key << 2) | base_code(base).unwrap() as u128;
    }
    visit(key);
    for &base in &read[k..] {
        key = ((key << 2) | base_code(base).unwrap() as u128) & mask;
        visit(key);
    }
}

fn scan_long_kmers(read: &[u8], k: usize, mut visit: impl FnMut(&[u8])) {
    let mut encoded = Vec::with_capacity(read.len());
    encoded.extend(read.iter().map(|&base| base_code(base).unwrap()));
    for window in encoded.windows(k) {
        visit(window);
    }
}

fn any_short_kmer(read: &[u8], k: usize, mut matches: impl FnMut(u64) -> bool) -> bool {
    let mask = short_mask(k);
    let mut key = 0_u64;
    for &base in &read[..k] {
        key = (key << 2) | base_code(base).unwrap() as u64;
    }
    if matches(key) {
        return true;
    }
    for &base in &read[k..] {
        key = ((key << 2) | base_code(base).unwrap() as u64) & mask;
        if matches(key) {
            return true;
        }
    }
    false
}

fn any_medium_kmer(read: &[u8], k: usize, mut matches: impl FnMut(u128) -> bool) -> bool {
    let mask = medium_mask(k);
    let mut key = 0_u128;
    for &base in &read[..k] {
        key = (key << 2) | base_code(base).unwrap() as u128;
    }
    if matches(key) {
        return true;
    }
    for &base in &read[k..] {
        key = ((key << 2) | base_code(base).unwrap() as u128) & mask;
        if matches(key) {
            return true;
        }
    }
    false
}

fn any_long_kmer(read: &[u8], k: usize, matches: impl FnMut(&[u8]) -> bool) -> bool {
    let mut encoded = Vec::with_capacity(read.len());
    encoded.extend(read.iter().map(|&base| base_code(base).unwrap()));
    encoded.windows(k).any(matches)
}

fn reverse_complement(sequence: &[u8]) -> Vec<u8> {
    sequence
        .iter()
        .rev()
        .map(|&base| match base_code(base) {
            Some(code) => b"TGCA"[code as usize],
            None => base,
        })
        .collect()
}

fn build_kmer_dict(ref_set: &HashSet<Vec<u8>>, kmer_size: usize) -> KmerDict {
    let mut kmer_dict = KmerDict::new(kmer_size);
    for seq in ref_set {
        kmer_dict.insert_reference(seq, kmer_size);
    }
    kmer_dict
}

// 统计连续命中段的长短和方向，为后头的保留判定攒证据。
fn collect_runs_stats(read: &[u8], kmer_dict: &KmerDict, kmer_size: usize) -> [usize; 13] {
    let mut results = [0_usize; 13];

    if !KmerDict::is_valid_read(read, kmer_size) {
        return results;
    }

    let mut curr_dir = 0_usize;
    let mut curr_len = 0_usize;
    results[12] = read.len() - kmer_size + 1;

    kmer_dict.for_each_valid_read_orientation(read, kmer_size, |orient| {
        let orient = orient as usize;
        if orient != curr_dir {
            if curr_len > results[curr_dir] {
                results[curr_dir] = curr_len;
            }

            results[curr_dir + 4] += 1;
            curr_dir = orient;
            curr_len = 0;
        }

        if curr_dir != 0 {
            curr_len += 1;
            results[curr_dir + 8] += 1;
        }
    });

    if curr_len > results[curr_dir] {
        results[curr_dir] = curr_len;
    }

    results[curr_dir + 4] += 1;
    results
}

fn filter_read(read: &[u8], kmer_dict: &KmerDict, kmer_size: usize) -> bool {
    kmer_dict.read_has_hit(read, kmer_size)
}

fn is_close(a: f64, b: f64, abs_tol: f64) -> bool {
    let rel_tol = 1e-9;
    (a - b).abs() <= abs_tol.max(rel_tol * a.abs().max(b.abs()))
}

// 正反链证据掰掰手腕，胜出的方向才算这条 read 的朝向。
fn infer_orientation(stats: [usize; 13]) -> u8 {
    let fwd_l = stats[1] as f64;
    let rev_l = stats[2] as f64;
    let fwd_r = stats[5] as f64;
    let rev_r = stats[6] as f64;
    let fwd_n = stats[9] as f64;
    let rev_n = stats[10] as f64;
    let amb_n = stats[11] as f64;
    let tot_n = stats[12] as f64;

    if fwd_n <= 1.0 {
        if rev_n <= 1.0 {
            return if amb_n <= 1.0 { 0 } else { 3 };
        }

        return 2;
    } else if rev_n <= 1.0 {
        return 1;
    }

    let npr = 2.0 * fwd_n * rev_n;
    let nht = fwd_n + rev_n;
    let erc = npr / nht + 1.0;
    let vrn = npr * (npr - nht) / (nht * nht * (nht - 1.0));

    if (fwd_r + rev_r - erc) / vrn.sqrt() > -THR_1E5_1T {
        let ntt = if fwd_r > rev_r {
            fwd_n + fwd_r - rev_r
        } else {
            fwd_n + rev_r - fwd_r
        };
        let rex = fwd_n / ntt;

        if is_close(rex, 1.0, TOLERANCE)
            || (1.0 - rex) / (rex * (1.0 - rex) / ntt).sqrt() < THR_P95_2T
        {
            return 0;
        }
    }

    let erl = (tot_n.log2() + RUN_LEN_CONST).max(0.0) + 4.0;
    let mut orient = ((fwd_l > erl) as u8) + ((rev_l > erl) as u8) * 2;

    if orient != 3 {
        return orient;
    }

    let lpf = (1.0 / (1.0 - fwd_l + fwd_n))
        .ln()
        .mul_add(1.0 / fwd_l, 0.0)
        .exp();
    let lpr = (1.0 / (1.0 - rev_l + rev_n))
        .ln()
        .mul_add(1.0 / rev_l, 0.0)
        .exp();
    let fpz = is_close(lpf, 0.0, TOLERANCE);
    let rpz = is_close(lpr, 0.0, TOLERANCE);

    if fpz {
        orient = 2 - 2 * (rpz as u8);
    } else if rpz {
        orient = 1;
    } else if (is_close(lpf, 1.0, TOLERANCE) && is_close(lpr, 1.0, TOLERANCE))
        || (lpf - lpr).abs()
            / (lpf.powi(2) * (1.0 - lpf) / fwd_n + lpr.powi(2) * (1.0 - lpr) / rev_n).sqrt()
            < THR_P95_2T
    {
        orient = 0;
    }

    orient
}

// 多个 mate 打开成并排 reader，保证每次往下读还是成组的。
fn make_readers(paths: &[PathBuf], file_type: FileType) -> Result<Vec<RecordReader>, String> {
    let gm2_format = paths
        .first()
        .and_then(|path| path.extension())
        .is_some_and(|ext| ext == "gm2");

    paths
        .iter()
        .enumerate()
        .map(|(i, path)| {
            let suffix = if gm2_format {
                format!("/{}", i + 1)
            } else {
                String::new()
            };
            RecordReader::from_path(path, file_type, gm2_format, suffix).map_err(|e| e.to_string())
        })
        .collect()
}

enum LinkedReader {
    Files(Vec<RecordReader>),
    Tsr(Box<FamilyReader>),
}

impl LinkedReader {
    fn next(&mut self, records: &mut [Record]) -> Result<bool, String> {
        match self {
            Self::Files(r) => next_linked_read(r, records),
            Self::Tsr(r) => {
                let [a, b] = records else {
                    return Err("TSR requires two mates".into());
                };
                r.read_into([(&mut a.seq, &mut a.qual), (&mut b.seq, &mut b.qual)])
                    .map_err(|e| format!("TSR pair {}: {e}", r.ordinal() + 1))
            }
        }
    }
    fn write(
        &self,
        i: usize,
        record: &mut Record,
        out: &mut impl Write,
        format: FileType,
    ) -> Result<(), String> {
        match self {
            Self::Files(r) => r[i].write_current(record, out, format),
            Self::Tsr(r) => {
                record.title.clear();
                write!(&mut record.title, "read_{}/{}", r.ordinal(), i + 1)
                    .map_err(|e| e.to_string())?;
                write_record(out, record, format)
            }
        }
    }
}

// 成对数据要么一块儿读到，要么一块儿结束，别把 mate 拆散喽。
fn next_linked_read(readers: &mut [RecordReader], records: &mut [Record]) -> Result<bool, String> {
    debug_assert_eq!(readers.len(), records.len());
    let mut count = 0;
    for (reader, record) in readers.iter_mut().zip(records) {
        if reader.read_into(record).map_err(|e| e.to_string())? {
            count += 1;
        }
    }
    if count != 0 && count != readers.len() {
        return Err("paired input files contain different numbers of records".to_string());
    }
    Ok(count != 0)
}

fn write_record<W: Write>(out: &mut W, record: &Record, file_type: FileType) -> Result<(), String> {
    let marker = match file_type {
        FileType::Fasta => b'>',
        FileType::Fastq => b'@',
    };
    out.write_all(&[marker]).map_err(|e| e.to_string())?;
    out.write_all(&record.title).map_err(|e| e.to_string())?;
    out.write_all(b"\n").map_err(|e| e.to_string())?;
    out.write_all(&record.seq).map_err(|e| e.to_string())?;
    out.write_all(b"\n").map_err(|e| e.to_string())?;
    if file_type == FileType::Fastq {
        out.write_all(b"+\n").map_err(|e| e.to_string())?;
        out.write_all(&record.qual).map_err(|e| e.to_string())?;
        out.write_all(b"\n").map_err(|e| e.to_string())?;
    }
    Ok(())
}

// copy-only 模式不做判定，只把配对关系原样拢到输出里。
fn copy_reads(task: &Task, file_type: FileType) -> Result<(), String> {
    let output_path = task
        .out_dir
        .join(format!("{}{}", task.name, file_type.output_ext()));
    let mut readers = task.input.open(file_type)?;
    let mut out = BufWriter::new(File::create(output_path).map_err(|e| e.to_string())?);

    let mut records = vec![Record::default(); task.input.mates()];
    while readers.next(&mut records)? {
        for (i, record) in records.iter_mut().enumerate() {
            readers.write(i, record, &mut out, file_type)?;
        }
    }
    out.flush().map_err(|e| e.to_string())
}

enum Candidates {
    Fastx(PathBuf),
    Tsr(Mask),
}

// One routing decision per input pair. The same bits drive both output formats.
fn oriented_mates(orient: [u8; 2], paired: bool, linked: bool) -> u8 {
    if paired && (1..=2).contains(&orient[0]) && orient[0] == orient[1] {
        return 0;
    }
    if paired && linked && orient != [0, 0] {
        return 3;
    }
    u8::from(orient[0] != 0) | (u8::from(paired && orient[1] != 0) << 1)
}

fn run_length_filter(
    task: &Task,
    ref_set: &HashSet<Vec<u8>>,
    file_type: FileType,
    kmer_size: usize,
    bitmap: bool,
    clock: &mut Clock,
) -> Result<(Candidates, usize), String> {
    let output_path =
        task.out_dir
            .join("large_files")
            .join(format!("{}{}", task.name, file_type.output_ext()));
    let kmer_dict = build_kmer_dict(ref_set, kmer_size);
    clock.finish(Stage::Index);
    let mut readers = task.input.open(file_type)?;
    let mut out = if bitmap {
        None
    } else {
        Some(BufWriter::new(
            File::create(&output_path).map_err(|e| e.to_string())?,
        ))
    };
    let mut mask = Mask::new(task.keep_linked_mates);
    let mut records = vec![Record::default(); task.input.mates()];
    let mut total = 0;
    let mut orient = [0u8; 2];
    while readers.next(&mut records)? {
        clock.finish(Stage::Decode);
        for (dir, record) in orient.iter_mut().zip(&records) {
            *dir = infer_orientation(collect_runs_stats(&record.seq, &kmer_dict, kmer_size));
        }
        clock.finish(Stage::Orientation);
        let mates = oriented_mates(orient, records.len() == 2, task.keep_linked_mates);
        if bitmap {
            mask.push(mates);
        }
        for (i, record) in records.iter_mut().enumerate() {
            if mates & (1 << i) == 0 {
                continue;
            }
            if let Some(writer) = &mut out {
                if file_type == FileType::Fastq && record.seq.len() != record.qual.len() {
                    return Err("FASTQ sequence and quality lengths differ".into());
                }
                readers.write(i, record, writer, file_type)?;
            }
            total += record.seq.len();
        }
        clock.finish(Stage::Write);
    }
    clock.finish(Stage::Decode);
    let candidates = if let Some(mut out) = out {
        out.flush().map_err(|e| e.to_string())?;
        Candidates::Fastx(output_path)
    } else {
        Candidates::Tsr(mask)
    };
    clock.finish(Stage::Write);
    Ok((candidates, total))
}

fn next_temp_group(
    reader: &mut RecordReader,
    keep_linked_mates: bool,
) -> Result<Option<Vec<Record>>, String> {
    let Some(first) = reader.next_record().map_err(|e| e.to_string())? else {
        return Ok(None);
    };

    if !keep_linked_mates {
        return Ok(Some(vec![first]));
    }

    let second = reader
        .next_record()
        .map_err(|e| e.to_string())?
        .ok_or_else(|| {
            "interleaved paired-read temporary file has an odd number of records".to_string()
        })?;
    Ok(Some(vec![first, second]))
}

// 先算临时文件总碱基数，深度阈值才有靠谱的分母。
fn count_total_length_from_path(
    path: &Path,
    file_type: FileType,
    keep_linked_mates: bool,
    kmer_dict: &KmerDict,
    kmer_size: usize,
) -> Result<usize, String> {
    let mut reader = RecordReader::from_path(path, file_type, false, String::new())
        .map_err(|e| e.to_string())?;
    let mut total = 0;

    while let Some(group) = next_temp_group(&mut reader, keep_linked_mates)? {
        let keep = group
            .iter()
            .any(|record| filter_read(&record.seq, kmer_dict, kmer_size));
        if keep {
            total += group.iter().map(|record| record.seq.len()).sum::<usize>();
        }
    }

    Ok(total)
}

// Adaptive k is evaluated against the original orientation survivors on
// every pass, just as when reopening the temporary FASTQ. Count accepted
// groups (pairs or individual mates) in stream order before downsampling.
fn adaptive_mask(
    task: &Task,
    initial: &Mask,
    dict: &KmerDict,
    k: usize,
    interval: usize,
) -> Result<(usize, Mask), String> {
    let linked = task.keep_linked_mates;
    let mut selected = Mask::new(linked);
    let mut reader = task.input.open(FileType::Fastq)?;
    let mut pair = [Record::default(), Record::default()];
    let mut ordinal = 0;
    let mut passing = 0usize;
    let mut total = 0;
    while reader.next(&mut pair)? {
        let candidates = initial.mates(ordinal);
        ordinal += 1;
        let mut keep = 0;
        for (i, record) in pair.iter().enumerate() {
            if candidates & (1 << i) == 0 || !filter_read(&record.seq, dict, k) {
                continue;
            }
            passing += 1;
            if passing.is_multiple_of(interval) {
                keep |= if linked { 3 } else { 1 << i };
            }
            if linked {
                break;
            }
        }
        for (i, record) in pair.iter().enumerate() {
            if keep & (1 << i) != 0 {
                total += record.seq.len();
            }
        }
        selected.push(keep);
    }
    Ok((total, selected))
}

fn publish(temp_path: &Path, output_path: &Path, keep: bool) -> Result<(), String> {
    if !keep && fs::rename(temp_path, output_path).is_ok() {
        return Ok(());
    }
    fs::copy(temp_path, output_path).map_err(|e| e.to_string())?;
    if !keep {
        fs::remove_file(temp_path).map_err(|e| e.to_string())?;
    }
    Ok(())
}

fn kmer_filter(
    task: &Task,
    ref_set: &HashSet<Vec<u8>>,
    ref_length: f64,
    candidate: Candidates,
    file_type: FileType,
    mut total_length: usize,
    clock: &mut Clock,
) -> Result<Option<Mask>, String> {
    let name = &task.name;
    let log_path = task.log_path.as_deref();
    let keep_linked_mates = task.keep_linked_mates && task.input.mates() == 2;
    let mut kmer_size = task.kmer_size;
    let (min_depth, max_depth, max_size) = (task.min_depth, task.max_depth, task.max_size);
    let output_path = task
        .out_dir
        .join(format!("{}{}", name, file_type.output_ext()));
    let mut coverage = total_length as f64 / ref_length;
    let mut too_deep = coverage > max_depth as f64;
    let mut too_large = total_length / 1_000_000 > max_size as usize;

    let min_depth = (min_depth as f64).min(max_depth as f64 / 4.0);
    let initial_kmer_size = kmer_size;

    while kmer_size < 64 && (too_deep || too_large) {
        let last_kmer_size = kmer_size;
        let last_length = total_length;

        if coverage > 8.0 * max_depth as f64 || total_length / 1_000_000 > (6 * max_size) as usize {
            kmer_size += 6;
        } else {
            kmer_size += 2;
        }

        print_log(log_path, &format!("K-mer size for {name}: {kmer_size}"))?;
        let kmer_dict = build_kmer_dict(ref_set, kmer_size);
        total_length = match &candidate {
            Candidates::Fastx(path) => count_total_length_from_path(
                path,
                file_type,
                keep_linked_mates,
                &kmer_dict,
                kmer_size,
            )?,
            Candidates::Tsr(initial) => adaptive_mask(task, initial, &kmer_dict, kmer_size, 1)?.0,
        };
        coverage = total_length as f64 / ref_length;
        too_deep = coverage > max_depth as f64;
        too_large = total_length / 1_000_000 > max_size as usize;

        if coverage < min_depth {
            kmer_size = last_kmer_size;
            total_length = last_length;
            too_large = total_length / 1_000_000 > max_size as usize;
            break;
        }
    }

    if kmer_size == initial_kmer_size && !too_large {
        clock.finish(Stage::Adaptive);
        let mask = match candidate {
            Candidates::Tsr(mask) => Some(mask),
            Candidates::Fastx(path) => {
                publish(&path, &output_path, task.keep_temporaries)?;
                None
            }
        };
        clock.finish(Stage::Publish);
        return Ok(mask);
    }

    let kmer_dict = build_kmer_dict(ref_set, kmer_size);
    let interval = std::cmp::max(
        (total_length as f64 / 1e6 / max_size as f64).trunc() as usize,
        2,
    );
    let path = match candidate {
        Candidates::Fastx(path) => path,
        Candidates::Tsr(initial) => {
            let (_, mask) = adaptive_mask(
                task,
                &initial,
                &kmer_dict,
                kmer_size,
                if too_large { interval } else { 1 },
            )?;
            clock.finish(Stage::Adaptive);
            return Ok(Some(mask));
        }
    };
    let temp_path = &path;
    let mut i = 0_usize;
    let mut out = BufWriter::new(File::create(output_path).map_err(|e| e.to_string())?);

    let mut reader = RecordReader::from_path(temp_path, file_type, false, String::new())
        .map_err(|e| e.to_string())?;
    while let Some(linked_reads) = next_temp_group(&mut reader, keep_linked_mates)? {
        if keep_linked_mates {
            if linked_reads
                .iter()
                .any(|record| filter_read(record.seq.as_slice(), &kmer_dict, kmer_size))
            {
                i += 1;

                if too_large && !i.is_multiple_of(interval) {
                    continue;
                }

                for record in &linked_reads {
                    write_record(&mut out, record, file_type)?;
                }
            }
        } else if let Some(record) = linked_reads.first() {
            if filter_read(record.seq.as_slice(), &kmer_dict, kmer_size) {
                i += 1;

                if too_large && !i.is_multiple_of(interval) {
                    continue;
                }

                write_record(&mut out, record, file_type)?;
            }
        }
    }

    out.flush().map_err(|e| e.to_string())?;
    clock.finish(Stage::Adaptive);
    drop(reader);
    if !task.keep_temporaries {
        fs::remove_file(temp_path).map_err(|e| e.to_string())?;
    }
    clock.finish(Stage::Publish);
    Ok(None)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashMap;

    fn legacy_code(base: u8) -> Option<u8> {
        match base {
            b'A' | b'a' => Some(b'0'),
            b'C' | b'c' => Some(b'1'),
            b'G' | b'g' => Some(b'2'),
            b'T' | b't' | b'U' | b'u' => Some(b'3'),
            _ => None,
        }
    }

    fn legacy_dict(refs: &HashSet<Vec<u8>>, k: usize) -> HashMap<Vec<u8>, u8> {
        let mut map = HashMap::new();
        for reference in refs {
            let mut runs = Vec::new();
            let mut run = Vec::new();
            for &base in reference {
                if let Some(code) = legacy_code(base) {
                    run.push(code);
                } else if !run.is_empty() {
                    runs.push(std::mem::take(&mut run));
                }
            }
            if !run.is_empty() {
                runs.push(run);
            }
            for forward in runs {
                let reverse: Vec<u8> = forward
                    .iter()
                    .rev()
                    .map(|base| b'3' - (*base - b'0'))
                    .collect();
                for (sequence, orient) in [(&forward, 1_u8), (&reverse, 2_u8)] {
                    for window in sequence.windows(k) {
                        *map.entry(window.to_vec()).or_insert(0) |= orient;
                    }
                }
            }
        }
        map
    }

    fn legacy_orientations(read: &[u8], map: &HashMap<Vec<u8>, u8>, k: usize) -> Vec<u8> {
        let Some(encoded) = read
            .iter()
            .map(|&base| legacy_code(base))
            .collect::<Option<Vec<_>>>()
        else {
            return Vec::new();
        };
        encoded
            .windows(k)
            .map(|window| map.get(window).copied().unwrap_or(0))
            .collect()
    }

    fn new_orientations(read: &[u8], dict: &KmerDict, k: usize) -> Vec<u8> {
        let mut result = Vec::new();
        if KmerDict::is_valid_read(read, k) {
            dict.for_each_valid_read_orientation(read, k, |orient| result.push(orient));
        }
        result
    }

    #[test]
    fn header_uses_three_bytes_for_each_length() {
        let (record_len, has_quality, sequence_len) =
            parse_gm2_header([0x01, 0x02, 0x03, 0x84, 0x05, 0x06]);
        assert_eq!(record_len, 0x010203);
        assert!(has_quality);
        assert_eq!(sequence_len, 0x040506);
    }

    #[test]
    fn compact_dictionary_matches_legacy_orientations() {
        let mut seed = 7_u64;
        let mut primary = Vec::new();
        for _ in 0..180 {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            primary.push(b"ACGT"[((seed >> 32) & 3) as usize]);
        }
        let mut split = primary.clone();
        split[80] = b'N';
        let refs = HashSet::from([primary.clone(), split]);
        let mut lower = primary[20..140].to_vec();
        lower.make_ascii_lowercase();
        let mut with_u = primary[30..150].to_vec();
        for base in &mut with_u {
            if *base == b'T' {
                *base = b'U';
            }
        }
        let mut ambiguous = primary[40..160].to_vec();
        ambiguous[12] = b'N';
        let reads = vec![primary[0..120].to_vec(), lower, with_u, ambiguous];

        for k in [1, 3, 10, 11, 12, 18, 32, 33, 64, 65] {
            let legacy = legacy_dict(&refs, k);
            let compact = build_kmer_dict(&refs, k);
            for read in &reads {
                let expected = legacy_orientations(read, &legacy, k);
                let actual = new_orientations(read, &compact, k);
                assert_eq!(
                    actual,
                    expected,
                    "k={k}, read={:?}",
                    String::from_utf8_lossy(read)
                );
                assert_eq!(
                    filter_read(read, &compact, k),
                    expected.iter().any(|&hit| hit != 0)
                );
            }
        }
    }
}
