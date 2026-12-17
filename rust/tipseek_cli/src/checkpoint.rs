//! A generation belongs to one extraction. Publish a receipt only after rescue
//! and QC have both returned, even when the sample recovered zero targets.
use super::*;

pub fn atomic(path: &Path, data: &str) -> Result<(), String> {
    let temp = path.with_file_name(format!(
        "{}.tmp",
        path.file_name().unwrap().to_string_lossy()
    ));
    fs::write(&temp, data)
        .and_then(|_| fs::rename(&temp, path))
        .map_err(|e| format!("{}: {e}", path.display()))
}

pub fn records(opt: &Options) -> PathBuf {
    let root = PathBuf::from(&opt.output);
    if opt.commands.iter().all(|x| {
        matches!(
            x.as_str(),
            "stats" | "tree" | "combine" | "trim" | "consensus"
        )
    }) {
        root.join(".tipseek/workflows").join(opt.commands.join("-"))
    } else {
        root
    }
}

pub fn enabled(opt: &Options) -> bool {
    opt.assembly_mode == "uce" && !opt.legacy_uce_filter && opt.commands == ["filter", "assemble"]
}

#[derive(Debug)]
pub struct Plan {
    pub dir: PathBuf,
    pub samples: Vec<Sample>,
    pub reused: BTreeSet<String>,
    pub manifest: String,
    pub complete: bool,
}

fn field<'a>(data: &'a str, name: &str) -> Result<&'a str, String> {
    data.lines()
        .filter_map(|s| s.split_once('\t'))
        .find(|(k, _)| *k == name)
        .map(|(_, v)| v)
        .ok_or_else(|| format!("missing {name} in workflow metadata"))
}

fn compatible(old: &str, new: &str) -> Result<usize, String> {
    let shared = |s: &str| {
        !s.starts_with("sample.")
            && !s.starts_with("sample_list_metadata\t")
            && !s.starts_with("sample_count\t")
            && !s.starts_with("generation\t")
    };
    if !old
        .lines()
        .filter(|s| shared(s))
        .eq(new.lines().filter(|s| shared(s)))
    {
        return Err("--resume refused: parameters, software or references changed".into());
    }
    let count: usize = field(old, "sample_count")?
        .parse()
        .map_err(|_| "invalid sample count")?;
    let before: Vec<_> = old.lines().filter(|s| s.starts_with("sample.")).collect();
    let after: Vec<_> = new.lines().filter(|s| s.starts_with("sample.")).collect();
    if count == 0
        || count != before.len() / 2
        || !after.starts_with(&before)
        || before.len() % 2 != 0
    {
        return Err("--resume refused: existing sample names, row order or read identities changed; append new rows only".into());
    }
    Ok(count)
}

fn checksum(dir: &Path, name: &str, text: &str) -> String {
    let mut digest = Sha256::new();
    digest.update(dir.file_name().unwrap().as_encoded_bytes());
    digest.update([0]);
    digest.update(name.as_bytes());
    digest.update([0]);
    digest.update(text.as_bytes());
    format!("{:x}", digest.finalize())
}

impl Plan {
    pub fn prepare(opt: &Options, samples: &[Sample], started: u128) -> Result<Self, String> {
        let root = Path::new(&opt.output);
        for sample in samples {
            if root.join(&sample.name).is_symlink() {
                return Err(format!(
                    "sample directory must not be a symlink: {}",
                    sample.name
                ));
            }
        }
        let mut manifest = workflow_manifest_text(opt, samples)?;
        let mut reused = BTreeSet::new();
        let mut complete = false;
        let base = root.join(".tipseek/uce");
        let dir;
        if opt.resume {
            let old = fs::read_to_string(root.join("workflow_manifest.tsv"))
                .map_err(|_| "--resume requires a previous extraction manifest")?;
            let n = compatible(&old, &manifest)?;
            let generation = field(&old, "generation")?;
            if generation.is_empty() || !generation.bytes().all(|x| x.is_ascii_digit() || x == b'-')
            {
                return Err("invalid checkpoint generation".into());
            }
            dir = base.join(generation);
            if !dir.is_dir() {
                return Err("missing checkpoint directory".into());
            }
            let status =
                fs::read_to_string(root.join("workflow_status.tsv")).map_err(|e| e.to_string())?;
            field(&status, "run_id")?;
            let success = match field(&status, "state")? {
                "succeeded" => true,
                "running" | "interrupted" | "failed" => false,
                _ => return Err("unknown workflow state".into()),
            };
            for sample in &samples[..n] {
                let path = dir.join(format!("{}.tsv", sample.name));
                if path.try_exists().map_err(|e| e.to_string())? {
                    let saved = fs::read_to_string(path).map_err(|e| e.to_string())?;
                    let (hash, saved) = saved.split_once('\n').ok_or("truncated sample receipt")?;
                    if hash != checksum(&dir, &sample.name, saved) {
                        return Err(format!("invalid sample receipt for {}", sample.name));
                    }
                    let sample_dir = root.join(&sample.name);
                    integrity::verify_rows(&sample_dir, saved)?;
                    let results = sample_dir.join("results");
                    if results.is_dir() {
                        let names: BTreeSet<_> = saved
                            .lines()
                            .filter_map(|s| s.split_once('\t').map(|x| x.0))
                            .collect();
                        for entry in fs::read_dir(results).map_err(|e| e.to_string())? {
                            let file = entry.map_err(|e| e.to_string())?.file_name();
                            let name = format!("results/{}", file.to_string_lossy());
                            if name.ends_with(".fasta") && !names.contains(name.as_str()) {
                                return Err(format!(
                                    "unregistered result {name} for {}",
                                    sample.name
                                ));
                            }
                        }
                    }
                    if !saved
                        .lines()
                        .any(|s| s.starts_with("uce_assembly_summary.csv\t"))
                    {
                        return Err(format!("incomplete receipt for {}", sample.name));
                    }
                    reused.insert(sample.name.clone());
                } else if success {
                    return Err(format!("missing completion receipt for {}", sample.name));
                }
            }
            for sample in &samples[n..] {
                if root
                    .join(&sample.name)
                    .try_exists()
                    .map_err(|e| e.to_string())?
                {
                    return Err(format!(
                        "appended sample directory already exists: {}",
                        sample.name
                    ));
                }
            }
            if success {
                integrity::verify(root, root)?;
                let inventory = fs::read_to_string(root.join("workflow_outputs.tsv"))
                    .map_err(|e| e.to_string())?;
                if inventory
                    .lines()
                    .skip(1)
                    .filter(|s| s.starts_with(".tipseek/uce/"))
                    .count()
                    != n
                    || !inventory
                        .lines()
                        .any(|s| s.starts_with("sample_summary.tsv\t"))
                {
                    return Err("incomplete batch inventory".into());
                }
            }
            complete = success && n == samples.len();
            eprintln!(
                "Verified {} of {} samples; {} pending",
                reused.len(),
                samples.len(),
                samples.len() - reused.len()
            );
        } else {
            dir = base.join(format!("{started}-{}", std::process::id()));
            fs::create_dir_all(&base)
                .and_then(|_| fs::create_dir(&dir))
                .map_err(|e| e.to_string())?;
        }
        manifest.push_str(&format!(
            "generation\t{}\n",
            dir.file_name().unwrap().to_string_lossy()
        ));
        Ok(Self {
            samples: samples.to_vec(),
            dir,
            reused,
            manifest,
            complete,
        })
    }

    // Move interrupted data aside instead of mixing it into the new assembly.
    pub fn start(&self, opt: &Options, samples: &[Sample], started: u128) -> Result<(), String> {
        let root = Path::new(&opt.output);
        atomic(&root.join("workflow_manifest.tsv"), &self.manifest)?;
        if opt.resume {
            for sample in samples.iter().filter(|s| !self.reused.contains(&s.name)) {
                let archive = self
                    .dir
                    .join(format!("partial-{started}"))
                    .join(&sample.name);
                for relative in [
                    sample.name.clone(),
                    format!(".uce_rescue_stage/{}", sample.name),
                    format!(".uce_rescue_backups/{}_r1", sample.name),
                    format!(".uce_rescue_backups/{}_r2", sample.name),
                ] {
                    let source = root.join(&relative);
                    if source.try_exists().map_err(|e| e.to_string())? {
                        let target = archive.join(relative);
                        fs::create_dir_all(target.parent().unwrap())
                            .and_then(|_| fs::rename(source, &target))
                            .map_err(|e| e.to_string())?;
                    }
                }
            }
        }
        Ok(())
    }

    pub fn finish_sample(&self, root: &Path, sample: &Sample) -> Result<(), String> {
        let dir = root.join(&sample.name);
        let summary = read_uce_summary(&dir.join("uce_assembly_summary.csv"))?;
        if !summary.headers.iter().any(|h| h == "locus")
            || !summary.headers.iter().any(|h| h == "accepted")
        {
            return Err("missing or invalid uce_assembly_summary.csv".into());
        }
        for (name, row) in &summary.rows {
            if uce_row_accepted(Some(row)) {
                let path = dir.join("results").join(format!("{name}.fasta"));
                if path.is_symlink()
                    || !path.is_file()
                    || fs::metadata(&path).map_err(|e| e.to_string())?.len() == 0
                {
                    return Err(format!("missing or empty {}", path.display()));
                }
            }
        }
        let text = integrity::sample_outputs(&dir)?;
        let hash = checksum(&self.dir, &sample.name, &text);
        atomic(
            &self.dir.join(format!("{}.tsv", sample.name)),
            &format!("{hash}\n{text}"),
        )
    }

    // The batch inventory seals the receipts; each receipt seals its sample.
    pub fn inventory(&self, root: &Path, opt: &Options) -> Result<String, String> {
        let mut text = String::from(integrity::HEADER);
        for sample in &self.samples {
            let path = self.dir.join(format!("{}.tsv", sample.name));
            text.push_str(&integrity::row(root, &path)?);
        }
        let mut reports = vec!["sample_summary.tsv"];
        if opt.flank_stats {
            reports.push("uce_flanks.tsv");
        }
        if opt.workflow_profile {
            reports.extend([
                "workflow_profile.tsv",
                "resource_usage.tsv",
                "run_summary.json",
            ]);
        }
        if opt.cleanup_intermediates {
            reports.push(if opt.cleanup_dry_run {
                "cleanup_preview.tsv"
            } else {
                "cleanup_manifest.tsv"
            });
        }
        for name in reports {
            text.push_str(&integrity::row(root, &root.join(name))?);
        }
        Ok(text)
    }
}
