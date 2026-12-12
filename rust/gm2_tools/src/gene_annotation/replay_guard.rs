//! Public replay publishes a new directory only after all families have succeeded.
use super::*;
use sha2::{Digest, Sha256};

fn fingerprint(path: &Path) -> io::Result<String> {
    let mut hash = Sha256::new();
    io::copy(&mut File::open(path)?, &mut hash)?;
    Ok(format!("{:x}", hash.finalize()))
}

fn dependencies(annotation: &Path, input: &Path) -> io::Result<BTreeMap<String, String>> {
    fn collect(root: &Path, path: &Path, rows: &mut BTreeMap<String, String>) -> io::Result<()> {
        if path.is_dir() {
            if path.is_symlink() {
                return Err(io::Error::other("unexpected directory link in SCO cache"));
            }
            for child in sorted_directory_paths(path)? {
                collect(root, &child, rows)?;
            }
        } else {
            let key = path
                .strip_prefix(root)
                .unwrap()
                .to_string_lossy()
                .into_owned();
            if key.contains(['\t', '\n', '\r']) {
                return Err(io::Error::other("invalid SCO cache path"));
            }
            rows.insert(key, fingerprint(path)?);
        }
        Ok(())
    }
    let mut rows = BTreeMap::new();
    for sample in sorted_directory_paths(&input.join("samples"))? {
        let candidates = sample.join("candidates");
        if candidates.is_dir() {
            for file in sorted_directory_paths(&candidates)? {
                if family_id(&file).is_some() && file.is_file() {
                    collect(input, &file, &mut rows)?;
                }
            }
        }
    }
    for name in [
        "manifest/id_map.tsv",
        "manifest/backend.tsv",
        "manifest/derived_proteins",
        "manifest/candidate_manifest.tsv",
        "manifest/reference_translation.tsv",
        "raw_miniprot",
        "raw_exonerate",
        "sco",
    ] {
        let path = annotation.join(name);
        if path.try_exists()? {
            collect(annotation, &path, &mut rows)?;
        }
    }
    Ok(rows)
}

pub(super) fn seal(annotation: &Path, input: &Path) -> io::Result<()> {
    let entries = dependencies(annotation, input)?;
    let mut writer = BufWriter::new(File::create(annotation.join("manifest/replay.sha256"))?);
    for (key, digest) in entries {
        writeln!(writer, "{digest}\t{key}")?;
    }
    writer.flush()
}

#[allow(clippy::too_many_arguments)]
pub(super) fn replay(
    annotation: &Path,
    input: &Path,
    out: &Path,
    workers: usize,
    requested: Option<&str>,
    fixed: Option<&Path>,
    config: ModelConfig,
    reads: Option<&Path>,
) -> io::Result<()> {
    if out.try_exists()? {
        return Err(io::Error::new(
            io::ErrorKind::AlreadyExists,
            "recover-sco requires a new output directory; original annotations are protected",
        ));
    }
    ensure_nonoverlapping_paths(&[annotation, input], out)?;
    let seal = annotation.join("manifest/replay.sha256");
    let current = dependencies(annotation, input)?;
    if !current.keys().any(|k| k.starts_with("samples/")) {
        return Err(io::Error::other("empty SCO candidate input"));
    }
    if seal.try_exists()? {
        let text = fs::read_to_string(seal)?;
        let mut saved = BTreeMap::new();
        for line in text.lines() {
            let (value, key) = line
                .split_once('\t')
                .ok_or_else(|| io::Error::other("invalid SCO cache checksums"))?;
            saved.insert(key, value);
        }
        for (key, value) in &current {
            if saved.get(key.as_str()).copied() != Some(value.as_str()) {
                return Err(io::Error::other(format!(
                    "changed SCO cache input {key}; repeat annotation"
                )));
            }
        }
        for key in saved.keys() {
            if !key.starts_with("samples/") && !current.contains_key(*key) {
                return Err(io::Error::other(format!("missing SCO cache file {key}")));
            }
        }
    } else {
        eprintln!("Warning: legacy annotation lacks content checksums. Verify original inputs before using recovered sequences.");
    }
    let parent = out
        .parent()
        .ok_or_else(|| io::Error::other("invalid SCO destination"))?;
    fs::create_dir_all(parent)?;
    let temp = parent.join(format!(
        ".tipseek-replay-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap_or_default()
            .as_nanos()
    ));
    fs::create_dir(&temp)?;
    let staged = temp.join("output");
    let result = (|| {
        sco_rebuild::recover_with_reads(
            annotation, input, &staged, workers, requested, fixed, config, reads,
        )?;
        if sorted_directory_paths(&staged.join("sco"))?.is_empty() {
            return Err(io::Error::other("no matching SCO families"));
        }
        if out.try_exists()? {
            return Err(io::Error::other("SCO destination already exists"));
        }
        fs::rename(&staged, out)
    })();
    if let Err(e) = fs::remove_dir_all(&temp) {
        eprintln!("Unable to remove {}: {e}", temp.display());
    }
    result
}
