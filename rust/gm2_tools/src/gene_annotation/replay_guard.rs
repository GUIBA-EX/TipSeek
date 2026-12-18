//! Public replay publishes a new directory only after all families have succeeded.
use super::*;

// v1.7.3 wrote a BTreeMap ordered by the entire relative path. Keep that
// order when a directory name is a prefix of a sibling (a-1/ precedes a/).
// Only hold the entries of the directories on the current traversal stack.
fn dependencies(
    annotation: &Path,
    input: &Path,
    mut visit: impl FnMut(&str, &str) -> io::Result<()>,
) -> io::Result<()> {
    fn walk(
        root: &Path,
        path: &Path,
        visit: &mut impl FnMut(&str, &str) -> io::Result<()>,
    ) -> io::Result<()> {
        let metadata = fs::metadata(path)?;
        if metadata.is_dir() {
            if path.is_symlink() {
                return Err(io::Error::other("unexpected directory link in SCO cache"));
            }
            let mut children = Vec::new();
            for entry in fs::read_dir(path)? {
                let entry = entry?;
                let mut key = entry.file_name();
                if entry.file_type()?.is_dir() {
                    key.push("/");
                }
                children.push((key, entry.path()));
            }
            children.sort_unstable_by(|a, b| a.0.cmp(&b.0));
            for (_, child) in children {
                walk(root, &child, visit)?;
            }
        } else {
            let key = path.strip_prefix(root).unwrap().to_string_lossy();
            if key.contains(['\t', '\n', '\r']) {
                return Err(io::Error::other("invalid SCO cache path"));
            }
            let modified = metadata
                .modified()?
                .duration_since(std::time::UNIX_EPOCH)
                .map_err(io::Error::other)?
                .as_nanos();
            visit(&key, &format!("{}:{modified}", metadata.len()))?;
        }
        Ok(())
    }
    for name in [
        "annotation_store",
        "manifest/backend.tsv",
        "manifest/candidate_manifest.tsv",
        "manifest/derived_proteins",
        "manifest/id_map.tsv",
        "manifest/protein_alignments",
        "manifest/reference_translation.tsv",
        "raw_exonerate",
        "raw_miniprot",
    ] {
        let path = annotation.join(name);
        if path.try_exists()? {
            walk(annotation, &path, &mut visit)?;
        }
    }
    let mut samples = sorted_directory_paths(&input.join("samples"))?;
    samples.sort_by_cached_key(|p| p.join("candidates").into_os_string());
    for sample in samples {
        let candidates = sample.join("candidates");
        if candidates.is_dir() {
            for file in sorted_directory_paths(&candidates)? {
                if family_id(&file).is_some() && file.is_file() {
                    walk(input, &file, &mut visit)?;
                }
            }
        }
    }
    let sco = annotation.join("sco");
    if sco.try_exists()? {
        walk(annotation, &sco, &mut visit)?;
    }
    Ok(())
}

pub(super) fn seal(annotation: &Path, input: &Path) -> io::Result<()> {
    let path = annotation.join("manifest/replay.tsv");
    let partial = path.with_extension("tsv.partial");
    let mut writer = BufWriter::new(File::create(&partial)?);
    dependencies(annotation, input, |key, metadata| {
        writeln!(writer, "{metadata}\t{key}")
    })?;
    writer.flush()?;
    drop(writer);
    fs::rename(partial, path)
}

fn validate(annotation: &Path, input: &Path) -> io::Result<()> {
    let seal = annotation.join("manifest/replay.tsv");
    // An interrupted seal must never be treated as a legacy cache.
    if seal.with_extension("tsv.partial").try_exists()? {
        return Err(io::Error::other(
            "incomplete SCO replay manifest; repeat annotation",
        ));
    }
    if annotation.join("annotation_store").try_exists()?
        && (!seal.try_exists()?
            || ["raw_miniprot", "raw_exonerate", "gff3"]
                .iter()
                .any(|dir| annotation.join(dir).exists()))
    {
        return Err(io::Error::other("incomplete or mixed TSA cache"));
    }
    let mut saved = if seal.try_exists()? {
        Some(BufReader::new(File::open(seal)?).lines())
    } else {
        eprintln!("Warning: legacy annotation lacks file metadata. Verify original inputs before using recovered sequences.");
        None
    };
    let mut candidates = false;
    dependencies(annotation, input, |key, metadata| {
        candidates |= key.starts_with("samples/");
        let Some(rows) = &mut saved else {
            return Ok(());
        };
        // Replay permits a subset of samples, but never new or changed
        // inputs, or missing entries in the alignment cache.
        for row in rows {
            let row = row?;
            let (value, old) = row
                .split_once('\t')
                .ok_or_else(|| io::Error::other("invalid SCO cache metadata"))?;
            if old < key {
                if old.starts_with("samples/") {
                    continue;
                }
                return Err(io::Error::other(format!("missing SCO cache file {old}")));
            }
            if old == key && value == metadata {
                return Ok(());
            }
            break;
        }
        Err(io::Error::other(format!(
            "changed SCO cache input {key}; repeat annotation"
        )))
    })?;
    if !candidates {
        return Err(io::Error::other("empty SCO candidate input"));
    }
    if let Some(rows) = saved {
        for row in rows {
            let row = row?;
            let (_, key) = row
                .split_once('\t')
                .ok_or_else(|| io::Error::other("invalid SCO cache metadata"))?;
            if !key.starts_with("samples/") {
                return Err(io::Error::other(format!("missing SCO cache file {key}")));
            }
        }
    }
    Ok(())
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
    reads: sco_rebuild::ReadInputs<'_>,
) -> io::Result<()> {
    if out.try_exists()? {
        return Err(io::Error::new(
            io::ErrorKind::AlreadyExists,
            "recover-sco requires a new output directory; original annotations are protected",
        ));
    }
    let mut roots = vec![annotation, input];
    if reads.mode != sco_rebuild::Mode::P2 && reads.rescue.is_none() {
        return Err(io::Error::other(
            "Selected SCO mode requires --rescue-reads-root",
        ));
    }
    if reads.mode == sco_rebuild::Mode::P3d {
        if reads.library.is_none() || reads.panel.is_none() {
            return Err(io::Error::other(
                "Sensitive requires --sco-library and --rescue-panel",
            ));
        }
    } else if reads.library.is_some() {
        return Err(io::Error::other(
            "--sco-library requires --sco-mode sensitive",
        ));
    }
    if reads.panel.is_some() && reads.rescue.is_none() {
        return Err(io::Error::other(
            "--rescue-panel requires --rescue-reads-root",
        ));
    }
    for root in [reads.rescue, reads.panel].into_iter().flatten() {
        if !root.is_dir() {
            return Err(io::Error::other(format!(
                "missing rescue input directory {}",
                root.display()
            )));
        }
        roots.push(root);
    }
    ensure_nonoverlapping_paths(&roots, out)?;
    let check_time = stage_profile::CHECK.start();
    validate(annotation, input)?;
    drop(check_time);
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
        // Record the preset independently of all frozen biological output files.
        let mode = match reads.mode {
            sco_rebuild::Mode::P3 => "standard",
            sco_rebuild::Mode::P3d => "sensitive",
            sco_rebuild::Mode::P2 => "p2",
            sco_rebuild::Mode::P3a => "p3a",
            sco_rebuild::Mode::P3c => "p3c",
        };
        fs::write(
            staged.join("manifest/sco_mode.tsv"),
            format!(
                "mode\tpanel\twhole_library\n{mode}\t{}\t{}\n",
                reads.panel.is_some(),
                reads.library.is_some()
            ),
        )?;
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tests::temporary_test_directory;

    #[test]
    fn streamed_metadata_matches_sorted_v173_paths_and_allows_sample_subsets() {
        let root = temporary_test_directory("streamed_replay");
        let input = root.join("input");
        let cache = root.join("annotation");
        let mut expected = BTreeMap::new();
        for key in [
            "samples/a/candidates/f1.fa",
            "samples/a-1/candidates/f2.fasta",
            "manifest/derived_proteins/f1.faa",
            "manifest/backend.tsv",
            "manifest/candidate_manifest.tsv",
            "manifest/protein_alignments/f1.faa",
            "manifest/reference_translation.tsv",
            "manifest/id_map.tsv",
            "raw_miniprot/a/f1/m.gff3",
            "raw_miniprot/a/f1-2/m.gff3",
            "raw_exonerate/a/f1/x.vulgar",
            "sco/f1.fasta",
        ] {
            let file = if key.starts_with("samples/") {
                input.join(key)
            } else {
                cache.join(key)
            };
            fs::create_dir_all(file.parent().unwrap()).unwrap();
            fs::write(&file, key).unwrap();
            let stamp = file
                .metadata()
                .unwrap()
                .modified()
                .unwrap()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos();
            expected.insert(key, format!("{}:{stamp}\t{key}\n", key.len()));
        }
        let manifest = cache.join("manifest/replay.tsv");
        let legacy = expected.into_values().collect::<String>();
        seal(&cache, &input).unwrap();
        assert_eq!(fs::read_to_string(&manifest).unwrap(), legacy);
        validate(&cache, &input).unwrap();
        fs::remove_file(input.join("samples/a-1/candidates/f2.fasta")).unwrap();
        validate(&cache, &input).unwrap();
        let extra = cache.join("raw_miniprot/a/f1/unexpected");
        fs::write(&extra, "changed").unwrap();
        assert!(validate(&cache, &input).is_err());
        fs::remove_file(extra).unwrap();
        fs::remove_file(cache.join("sco/f1.fasta")).unwrap();
        assert!(validate(&cache, &input)
            .unwrap_err()
            .to_string()
            .contains("missing SCO cache file"));
        fs::write(&manifest, "broken").unwrap();
        assert!(validate(&cache, &input).is_err());
        fs::remove_file(&manifest).unwrap();
        let partial = manifest.with_extension("tsv.partial");
        fs::write(&partial, "interrupted").unwrap();
        assert!(validate(&cache, &input)
            .unwrap_err()
            .to_string()
            .contains("incomplete SCO replay"));
        fs::remove_file(partial).unwrap();
        validate(&cache, &input).unwrap();
        fs::remove_dir_all(root).unwrap();
    }

    #[cfg(unix)]
    #[test]
    fn replay_rejects_directory_links() {
        let root = temporary_test_directory("linked_cache");
        fs::create_dir_all(root.join("manifest")).unwrap();
        std::os::unix::fs::symlink(&root, root.join("raw_miniprot")).unwrap();
        assert!(seal(&root, &root)
            .unwrap_err()
            .to_string()
            .contains("directory link"));
        assert!(!root.join("manifest/replay.tsv").exists());
        fs::remove_dir_all(root).unwrap();
    }
}
