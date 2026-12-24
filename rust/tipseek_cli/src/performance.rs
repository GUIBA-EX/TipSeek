//! Optional component timings for a single CLI invocation. Consume only
//! known numeric counters and forward the original stderr unchanged.
use super::*;
use std::io::Write;
use std::sync::OnceLock;

#[derive(Default)]
struct Stats {
    stages: String,
    mainfilter: String,
    caches: String,
    frozen: BTreeMap<PathBuf, Storage>,
    candidates: Option<u64>,
    sco_elapsed: Option<f64>,
    exon_elapsed: Option<f64>,
}
static PROFILE: OnceLock<Mutex<Stats>> = OnceLock::new();

pub(super) fn enable() {
    PROFILE.get_or_init(Default::default);
}

fn record(line: &[u8], sample: &str) {
    let Ok(text) = std::str::from_utf8(line) else {
        return;
    };
    let mut fields = text.trim_end().split('\t');
    let Some(module) = fields.next() else { return };
    match module {
        "mainfilter_profile" => {
            if let (Some(stage), Some(seconds), Some(peak)) =
                (fields.next(), fields.next(), fields.next())
            {
                if seconds.parse::<f64>().is_ok() && (peak == "NA" || peak.parse::<u64>().is_ok()) {
                    let mut stats = PROFILE.get().unwrap().lock().unwrap();
                    stats
                        .stages
                        .push_str(&format!("{module}\t{stage}\t{seconds}\n"));
                    stats
                        .mainfilter
                        .push_str(&format!("{sample}\t{stage}\t{seconds}\t{peak}\n"));
                }
            }
        }
        "EXON_PROFILE" | "SCO_PROFILE" | "refilter_profile" | "assembly_profile" => {
            if let (Some(stage), Some(seconds)) = (fields.next(), fields.next()) {
                if let Ok(value) = seconds.parse::<f64>() {
                    let mut stats = PROFILE.get().unwrap().lock().unwrap();
                    if stage == "wall.total" {
                        match module {
                            "EXON_PROFILE" => stats.exon_elapsed = Some(value),
                            "SCO_PROFILE" => stats.sco_elapsed = Some(value),
                            _ => {}
                        }
                    }
                    stats
                        .stages
                        .push_str(&format!("{module}\t{stage}\t{seconds}\n"));
                }
            }
        }
        "EXON_COUNT" if fields.next() == Some("candidates") => {
            if let Some(n) = fields.next().and_then(|s| s.parse().ok()) {
                PROFILE.get().unwrap().lock().unwrap().candidates = Some(n);
            }
        }
        "SCO_LIBRARY_CACHE" | "SCO_PROJECTION_CACHE" | "EXON_PROJECTION_CACHE" => {
            let mut stats = PROFILE.get().unwrap().lock().unwrap();
            let mut hits = 0;
            let mut misses = 0;
            for field in fields {
                if let Some((name, value)) = field.split_once('=') {
                    if let Ok(n) = value.parse::<u64>() {
                        match name {
                            "hits" | "memory" | "disk" => hits += n,
                            "misses" => misses += n,
                            _ => {}
                        }
                        stats.caches.push_str(&format!("{module}\t{name}\t{n}\n"));
                    }
                }
            }
            if hits + misses > 0 {
                let fraction = hits as f64 / (hits + misses) as f64;
                stats
                    .caches
                    .push_str(&format!("{module}\thit_fraction\t{fraction:.8}\n"));
            }
        }
        _ => {}
    }
}

pub(super) fn status(mut cmd: Command, name: &str) -> io::Result<std::process::ExitStatus> {
    let flag = match name {
        "MainFilterNew" => "TIPSEEK_MAINFILTER_PROFILE",
        "main_refilter_new" => "TIPSEEK_REFILTER_PROFILE",
        "main_assembler-original-rust" => "TIPSEEK_ASSEMBLER_PROFILE",
        "gene_workflow" => match cmd.get_args().next().and_then(|s| s.to_str()) {
            Some("annotate") => "TIPSEEK_EXON_PROFILE",
            Some("recover-sco") => "TIPSEEK_SCO_PROFILE",
            _ => return resources::status(&mut cmd),
        },
        _ => return resources::status(&mut cmd),
    };
    if PROFILE.get().is_none() {
        return resources::status(&mut cmd);
    }
    let sample = if name == "MainFilterNew" {
        let mut args = cmd.get_args();
        args.find(|a| *a == "-o");
        args.next()
            .and_then(|p| Path::new(p).file_name())
            .map(|s| manifest_value(s.to_string_lossy()))
            .unwrap_or_default()
    } else {
        String::new()
    };
    let (reader, writer) = io::pipe()?;
    cmd.env(flag, "1").stderr(writer);
    thread::scope(|scope| {
        let drain = scope.spawn(move || -> io::Result<()> {
            let mut buf = Vec::new();
            let mut r = io::BufReader::new(reader);
            while r.read_until(b'\n', &mut buf)? != 0 {
                let _ = io::stderr().write_all(&buf);
                record(&buf, &sample);
                buf.clear();
            }
            Ok(())
        });
        let status = resources::status(&mut cmd);
        drop(cmd);
        drain
            .join()
            .map_err(|_| io::Error::other("profile reader panicked"))??;
        status
    })
}

#[derive(Default)]
struct Storage {
    files: u64,
    bytes: u64,
    allocated: u64,
}
impl Storage {
    fn visit(&mut self, path: &Path) -> io::Result<()> {
        let m = path.symlink_metadata()?;
        if m.is_symlink() {
            return Ok(());
        }
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            self.allocated += m.blocks() * 512;
        }
        if m.is_dir() {
            for entry in fs::read_dir(path)? {
                self.visit(&entry?.path())?;
            }
        } else if m.is_file() {
            self.files += 1;
            self.bytes += m.len();
        }
        Ok(())
    }
}

// These trees are immutable after their respective stages. In particular,
// cleanup removes sample reads, never the cohort or its annotations.
pub(super) fn completed_size(stage: &str, path: &Path) -> u64 {
    if matches!(stage, "gene-cohort" | "exon-annotate") {
        if let Some(profile) = PROFILE.get() {
            let mut size = Storage::default();
            if size.visit(path).is_ok() {
                let bytes = size.bytes;
                profile.lock().unwrap().frozen.insert(path.to_owned(), size);
                return bytes;
            }
        }
    }
    profile_path_size(path)
}

pub(super) fn input_size(path: &Path) -> u64 {
    PROFILE
        .get()
        .and_then(|p| p.lock().unwrap().frozen.get(path).map(|s| s.bytes))
        .unwrap_or_else(|| profile_path_size(path))
}

pub(super) fn publish(
    root: &Path,
    wall_ms: u128,
    cpu_us: u64,
    peak: u64,
    tree: Option<u64>,
    interval: u64,
) -> Result<(), String> {
    let dir = root.join("performance");
    if dir.is_symlink() {
        return Err("performance directory cannot be a symlink".into());
    }
    fs::create_dir_all(&dir).map_err(|e| e.to_string())?;
    let mut storage = String::from("entry\tfiles\tlogical_bytes\tallocated_bytes\n");
    let mut entries = fs::read_dir(root)
        .and_then(|r| {
            r.map(|e| e.map(|e| e.path()))
                .collect::<io::Result<Vec<_>>>()
        })
        .map_err(|e| e.to_string())?;
    entries.sort();
    let mut files = 0;
    let mut bytes = 0;
    let mut allocated = 0;
    let mut sco_files = 0;
    let mut frozen = std::mem::take(&mut PROFILE.get().unwrap().lock().unwrap().frozen);
    for p in entries {
        if p == dir {
            continue;
        }
        let size = match frozen.remove(&p) {
            Some(size) => size,
            None => {
                let mut size = Storage::default();
                size.visit(&p).map_err(|e| e.to_string())?;
                size
            }
        };
        allocated += size.allocated;
        if p == root.join("sco") {
            sco_files = size.files;
        }
        let name = manifest_value(p.file_name().unwrap().to_string_lossy());
        storage.push_str(&format!(
            "{name}\t{}\t{}\t{}\n",
            size.files, size.bytes, size.allocated
        ));
        bytes += size.bytes;
        files += size.files;
    }
    let tree = tree.map_or_else(|| "null".into(), |v| v.to_string());
    let stats = PROFILE.get().unwrap().lock().unwrap();
    let mut stages = format!(
        "source\tstage\tseconds\nworkflow\ttotal\t{:.6}\n{}",
        wall_ms as f64 / 1000.,
        stats.stages
    );
    if let Ok(legacy) = fs::read_to_string(root.join("workflow_profile.tsv")) {
        for line in legacy.lines().skip(1) {
            let fields: Vec<_> = line.split('\t').collect();
            if fields.len() == 7 {
                if let Ok(ms) = fields[3].parse::<u128>() {
                    stages.push_str(&format!(
                        "{}:{}\t{}\t{:.6}\n",
                        fields[0],
                        fields[1],
                        fields[2],
                        ms as f64 / 1000.
                    ));
                }
            }
        }
    }
    checkpoint::atomic(&dir.join("stages.tsv"), &stages)?;
    if !stats.mainfilter.is_empty() {
        checkpoint::atomic(
            &dir.join("mainfilter.tsv"),
            &format!(
                "output\tstage\tseconds\tprocess_peak_so_far_kib\n{}",
                stats.mainfilter
            ),
        )?;
    }
    checkpoint::atomic(
        &dir.join("cache.tsv"),
        &format!("source\tcounter\tvalue\n{}", stats.caches),
    )?;
    checkpoint::atomic(&dir.join("storage.tsv"), &storage)?;
    let memory = format!(
        "max_process_rss_kib\tsampled_tree_peak_rss_kib\tinterval_ms\n{peak}\t{tree}\t{interval}\n"
    );
    checkpoint::atomic(&dir.join("memory.tsv"), &memory)?;
    let rate = |n: Option<u64>, seconds: Option<f64>| match (n, seconds) {
        (Some(count), Some(s)) if s > 0. => format!("{:.4}", count as f64 / s),
        _ => "null".to_owned(),
    };
    let summary = format!(
        concat!(
            "{{\n  \"elapsed_ms\": {}, \"cpu_us\": {},\n",
            "  \"max_process_rss_kib\": {}, \"sampled_tree_peak_rss_kib\": {},\n",
            "  \"tree_sample_interval_ms\": {}, \"files\": {},\n",
            "  \"logical_bytes\": {}, \"allocated_bytes\": {},\n",
            "  \"exon_candidates_per_s\": {}, \"sco_files_per_s\": {}\n}}\n"
        ),
        wall_ms,
        cpu_us,
        peak,
        tree,
        interval,
        files,
        bytes,
        allocated,
        rate(stats.candidates, stats.exon_elapsed),
        rate(Some(sco_files), stats.sco_elapsed)
    );
    checkpoint::atomic(&dir.join("summary.json"), &summary)
}
