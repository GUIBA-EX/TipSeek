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

pub fn outputs(root: &Path, assembled: bool) -> Result<String, String> {
    let mut rows = vec![];
    fn visit(
        root: &Path,
        dir: &Path,
        assembled: bool,
        rows: &mut Vec<String>,
    ) -> Result<(), String> {
        for entry in fs::read_dir(dir).map_err(|e| format!("{}: {e}", dir.display()))? {
            let entry = entry.map_err(|e| e.to_string())?;
            let path = entry.path();
            let kind = entry.file_type().map_err(|e| e.to_string())?;
            if kind.is_dir() {
                if assembled
                    && dir.parent() == Some(root)
                    && matches!(entry.file_name().to_str(), Some("filtered" | "filtered_pe"))
                {
                    continue;
                }
                visit(root, &path, assembled, rows)?;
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
            let name = rel.to_str().ok_or("non-UTF8 output path")?;
            if name.contains(['\t', '\n', '\r']) {
                return Err("invalid output path for TSV".into());
            }
            let size = entry.metadata().map_err(|e| e.to_string())?.len();
            let hash = file_sha256(&path).map_err(|e| format!("{name}: {e}"))?;
            rows.push(format!("{name}\t{size}\t{hash}\n"));
        }
        Ok(())
    }
    visit(root, root, assembled, &mut rows)?;
    rows.sort();
    Ok(format!(
        "relative_path\tsize_bytes\tsha256\n{}",
        rows.concat()
    ))
}

pub fn verify(root: &Path, assembled: bool) -> Result<(), String> {
    let saved = fs::read_to_string(root.join("workflow_outputs.tsv"))
        .map_err(|_| "missing workflow_outputs.tsv, rerun in a fresh directory")?;
    let current = outputs(root, assembled)?;
    if saved != current || saved.lines().count() < 2 {
        let files: std::collections::HashSet<_> = current.lines().collect();
        let name = saved
            .lines()
            .find(|row| !files.contains(row))
            .and_then(|r| r.split('\t').next())
            .unwrap_or("output set");
        return Err(format!("--resume refused: missing or changed {name}"));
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
