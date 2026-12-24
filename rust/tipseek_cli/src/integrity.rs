use super::*;

pub fn validate_pairs(samples: &[Sample]) -> Result<(), String> {
    for sample in samples {
        let error = || {
            format!(
                "{}: UCE requires distinct paired files (sample_id<TAB>R1<TAB>R2)",
                sample.name
            )
        };
        let a = Path::new(&sample.read1);
        let b = Path::new(sample.read2.as_deref().ok_or_else(error)?);
        if fs::canonicalize(a).map_err(|e| e.to_string())?
            == fs::canonicalize(b).map_err(|e| e.to_string())?
        {
            return Err(error());
        }
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            let first = fs::metadata(a).map_err(|e| e.to_string())?;
            let second = fs::metadata(b).map_err(|e| e.to_string())?;
            if (first.dev(), first.ino()) == (second.dev(), second.ino()) {
                return Err(error());
            }
        }
    }
    Ok(())
}

pub const HEADER: &str = "relative_path\tsize_bytes\tmodified_ns\n";

pub fn row(root: &Path, path: &Path) -> Result<String, String> {
    let name = path
        .strip_prefix(root)
        .map_err(|e| e.to_string())?
        .to_str()
        .ok_or("non-UTF8 output path")?;
    if name.contains(['\t', '\n', '\r']) {
        return Err("invalid output path for TSV".into());
    }
    let meta = fs::metadata(path).map_err(|e| format!("{name}: {e}"))?;
    let modified = meta
        .modified()
        .map_err(|e| e.to_string())?
        .duration_since(std::time::UNIX_EPOCH)
        .map_err(|e| e.to_string())?
        .as_nanos();
    Ok(format!("{name}\t{}\t{modified}\n", meta.len()))
}

pub fn outputs(root: &Path, assembled: bool) -> Result<String, String> {
    inventory(root, assembled, false)
}

pub fn sample_outputs(root: &Path) -> Result<String, String> {
    inventory(root, true, true)
}

fn inventory(root: &Path, assembled: bool, sample: bool) -> Result<String, String> {
    let mut rows = vec![];
    fn visit(
        root: &Path,
        dir: &Path,
        assembled: bool,
        sample: bool,
        rows: &mut Vec<String>,
    ) -> Result<(), String> {
        for entry in fs::read_dir(dir).map_err(|e| format!("{}: {e}", dir.display()))? {
            let entry = entry.map_err(|e| e.to_string())?;
            let path = entry.path();
            let kind = entry.file_type().map_err(|e| e.to_string())?;
            if kind.is_dir() {
                if dir == root
                    && (entry.file_name() == ".tipseek"
                        || (!sample && entry.file_name() == "performance"))
                {
                    continue;
                }
                if assembled
                    && (if sample {
                        dir == root
                    } else {
                        dir.parent() == Some(root)
                    })
                    && matches!(entry.file_name().to_str(), Some("filtered" | "filtered_pe"))
                {
                    continue;
                }
                visit(root, &path, assembled, sample, rows)?;
                continue;
            }
            let rel = path.strip_prefix(root).unwrap();
            if !kind.is_file()
                || matches!(
                    rel.to_str(),
                    Some(
                        "workflow_status.tsv"
                            | "workflow_manifest.tsv"
                            | "workflow_outputs.tsv"
                            | "workflow_status.tsv.tmp"
                            | "workflow_outputs.tsv.tmp"
                    )
                )
            {
                continue;
            }
            rows.push(row(root, &path)?);
        }
        Ok(())
    }
    visit(root, root, assembled, sample, &mut rows)?;
    rows.sort();
    Ok(format!("{HEADER}{}", rows.concat()))
}

pub fn verify(root: &Path, records: &Path) -> Result<(), String> {
    let saved = fs::read_to_string(records.join("workflow_outputs.tsv"))
        .map_err(|_| "missing workflow_outputs.tsv")?;
    verify_rows(root, &saved)
}

pub fn verify_rows(root: &Path, saved: &str) -> Result<(), String> {
    use std::path::Component;
    let mut lines = saved.lines();
    if lines.next() != Some(HEADER.trim_end()) || saved.lines().count() < 2 || root.is_symlink() {
        return Err(format!(
            "invalid receipt or sample directory: {}",
            root.display()
        ));
    }
    for line in lines {
        let (name, _) = line.split_once('\t').ok_or("invalid receipt row")?;
        let mut path = root.to_owned();
        for part in Path::new(name).components() {
            let Component::Normal(part) = part else {
                return Err("invalid receipt path".into());
            };
            path.push(part);
            if path.is_symlink() {
                return Err(format!("--resume refused: symlink at {name}"));
            }
        }
        if !path.is_file() || row(root, &path)?.trim_end() != line {
            return Err(format!("--resume refused: missing or changed {name}"));
        }
    }
    Ok(())
}

// Directory locks disappear when the process exits, including after a crash.
#[cfg(unix)]
pub fn lock(root: &Path) -> Result<fs::File, String> {
    use std::os::fd::AsRawFd;
    let handle = fs::File::open(root).map_err(|e| format!("{}: {e}", root.display()))?;
    // SAFETY: handle owns the descriptor throughout this call and the workflow.
    if unsafe { libc::flock(handle.as_raw_fd(), libc::LOCK_EX | libc::LOCK_NB) } != 0 {
        return Err(format!(
            "cannot lock {}: {}",
            root.display(),
            std::io::Error::last_os_error()
        ));
    }
    Ok(handle)
}

#[cfg(not(unix))]
pub fn lock(_root: &Path) -> Result<(), String> {
    Ok(())
}
