//! GeneMiner2-style queue: each worker handles one complete SCO, then immediately
//! claims another. Workers own isolated files; merge in sample/family order.
use super::*;
use std::cell::RefCell;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::Arc;

thread_local! {
    static FAMILY_BUDGET: RefCell<Option<(usize, Arc<AtomicUsize>)>> = const { RefCell::new(None) };
}

pub(super) fn candidate_width(fallback: usize) -> usize {
    FAMILY_BUDGET.with(|slot| {
        slot.borrow()
            .as_ref()
            .map_or(fallback, |(limit, remaining)| {
                // Include queued jobs: borrowing starts only as the pool drains.
                // Existing batches have allocations from a larger remaining count.
                (limit / remaining.load(Ordering::Relaxed).max(1)).max(1)
            })
    })
}

pub(super) struct Job {
    pub sample: String,
    family: String,
    pub candidate: PathBuf,
    pub reference: Option<PathBuf>,
    pub unanchored: HashSet<String>,
    output: PathBuf,
}

// Workers need only the set of unanchored candidate IDs, not a copy of
// candidate_assembly.tsv and a separate input tree for every family.
pub(super) fn read_unanchored(sample: &Path) -> io::Result<BTreeMap<String, HashSet<String>>> {
    let path = sample.join("candidate_assembly.tsv");
    let mut groups = BTreeMap::<String, HashSet<String>>::new();
    if !path.try_exists()? {
        return Ok(groups);
    }
    let mut table = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_path(&path)?;
    let headers = table.headers()?;
    let columns = ["family_id", "candidate", "assembler_seed_position"]
        .map(|name| headers.iter().position(|h| h == name));
    let mut row = csv::StringRecord::new();
    while table.read_record(&mut row)? {
        if let [Some(f), Some(c), Some(p)] = columns {
            if row.get(p) == Some("-2") {
                groups
                    .entry(row[f].to_owned())
                    .or_default()
                    .insert(row[c].to_owned());
            }
        }
    }
    Ok(groups)
}

// Only shared table destinations stay open. Per-family TSVs (masks,
// evidence, etc.) must not consume one descriptor per family.
struct Table {
    writer: BufWriter<File>,
    header: String,
    seen: Option<HashSet<String>>,
}

impl Table {
    fn open(path: &Path, relative: &Path, header: &str) -> io::Result<Self> {
        let file = fs::OpenOptions::new()
            .create(true)
            .append(true)
            .open(path)?;
        let mut writer = BufWriter::new(file);
        let mut existing = String::new();
        if writer.get_ref().metadata()?.len() == 0 {
            writer.write_all(header.as_bytes())?;
            existing.push_str(header);
        } else {
            BufReader::new(File::open(path)?).read_line(&mut existing)?;
        }
        let seen = matches!(
            relative.to_str(),
            Some("manifest/reference_translation.tsv" | "manifest/backend.tsv")
        )
        .then(HashSet::new);
        Ok(Self {
            writer,
            header: existing,
            seen,
        })
    }

    fn append(&mut self, path: &Path, header: &str, mut reader: impl BufRead) -> io::Result<()> {
        if self.header != header {
            return Err(io::Error::other(format!(
                "inconsistent worker table header: {}",
                path.display()
            )));
        }
        if let Some(seen) = &mut self.seen {
            for line in reader.lines() {
                let line = line?;
                if seen.insert(line.clone()) {
                    writeln!(self.writer, "{line}")?;
                }
            }
        } else {
            // Worker-generated tables are LF-terminated. Copy the body in
            // bulk, including any bytes already buffered by read_line.
            io::copy(&mut reader, &mut self.writer)?;
        }
        Ok(())
    }
}

#[derive(Default)]
struct Merger {
    tables: HashMap<PathBuf, Table>,
}

impl Merger {
    fn table(&mut self, path: &Path, destination: &Path, rel: &Path) -> io::Result<()> {
        self.append_table(BufReader::new(File::open(path)?), destination, rel)
    }

    fn append_table(
        &mut self,
        mut reader: impl BufRead,
        destination: &Path,
        rel: &Path,
    ) -> io::Result<()> {
        let mut header = String::new();
        reader.read_line(&mut header)?;
        if matches!(
            rel.parent().and_then(Path::to_str),
            Some("manifest" | "models")
        ) {
            // These names are fixed by the annotation schema.
            let table = match self.tables.entry(rel.to_owned()) {
                std::collections::hash_map::Entry::Occupied(e) => e.into_mut(),
                std::collections::hash_map::Entry::Vacant(e) => {
                    e.insert(Table::open(destination, rel, &header)?)
                }
            };
            table.append(rel, &header, reader)
        } else {
            let mut table = Table::open(destination, rel, &header)?;
            table.append(rel, &header, reader)?;
            table.writer.flush()
        }
    }

    fn finish(self) -> io::Result<()> {
        for mut table in self.tables.into_values() {
            table.writer.flush()?;
        }
        Ok(())
    }

    fn merge_tree(&mut self, source: &Path, target: &Path, relative: &Path) -> io::Result<()> {
        fs::create_dir_all(target)?;
        for path in sorted_directory_paths(source)? {
            let name = path.file_name().unwrap();
            let rel = relative.join(name);
            let destination = target.join(name);
            if path.is_dir() {
                // Only these trees have private <sample>/<family> leaves.
                // Never move a shared TSV or FASTA directory as a unit.
                let private = rel.components().count() == 3
                    && ["gff3", "raw_miniprot", "raw_exonerate"]
                        .iter()
                        .any(|prefix| rel.starts_with(prefix));
                if private && !destination.try_exists()? && fs::rename(&path, &destination).is_ok()
                {
                    continue;
                }
                self.merge_tree(&path, &destination, &rel)?;
            } else if rel == Path::new("manifest/execution.tsv") {
                continue;
            } else if path.extension().is_some_and(|x| x == "tsv") {
                self.table(&path, &destination, &rel)?;
            } else if !destination.exists() {
                fs::rename(&path, &destination)?;
            } else if rel.starts_with("manifest/derived_proteins")
                || path.extension().is_none_or(|x| x != "fasta")
            {
                if fs::read(&path)? != fs::read(&destination)? {
                    return Err(io::Error::other(format!(
                        "conflicting worker output: {}",
                        rel.display()
                    )));
                }
            } else {
                let mut file = fs::OpenOptions::new().append(true).open(&destination)?;
                io::copy(&mut File::open(&path)?, &mut file)?;
            }
        }
        Ok(())
    }
}

#[allow(clippy::too_many_arguments)]
pub(super) fn annotate(
    input: &Path,
    references: &Path,
    proteins: Option<&Path>,
    out: &Path,
    backend: &AnnotationBackend,
    workers: usize,
    max_intron: usize,
    minimum_coverage: f64,
    complete_coverage: f64,
    flank: usize,
    fragment_padding: usize,
    shadow: Option<&Path>,
    reads: Option<&ReadPool>,
    sco_reference: Option<&str>,
    compact: bool,
) -> io::Result<()> {
    let prep = stage_profile::INPUT.start();
    let reference_files: BTreeMap<_, _> = sorted_directory_paths(references)?
        .into_iter()
        .filter_map(|p| family_id(&p).map(|id| (id, p)))
        .collect();
    if out.exists() {
        fs::remove_dir_all(out)?;
    }
    let temporary = out.join(".family_workers");
    fs::create_dir_all(&temporary)?;
    let mut jobs = Vec::new();
    for sample_path in sorted_directory_paths(&input.join("samples"))? {
        let candidates = sample_path.join("candidates");
        if !candidates.is_dir() {
            continue;
        }
        let sample = sample_path
            .file_name()
            .unwrap()
            .to_string_lossy()
            .into_owned();
        let mut groups = read_unanchored(&sample_path)?;
        for path in sorted_directory_paths(&candidates)? {
            let Some(family) = family_id(&path) else {
                continue;
            };
            let task = temporary.join(format!("task_{:06}", jobs.len()));
            jobs.push(Job {
                sample: sample.clone(),
                reference: reference_files.get(&family).cloned(),
                candidate: path,
                unanchored: groups.remove(&family).unwrap_or_default(),
                family,
                output: task.join("output"),
            });
        }
    }
    drop(prep);
    let workers_time = stage_profile::ANNOTATE.start();
    let count_workers = workers.min(jobs.len());
    let spool_path = |i| temporary.join(format!("tables-{i}.bin"));
    let owners: Vec<_> = (0..jobs.len())
        .map(|_| AtomicUsize::new(usize::MAX))
        .collect();
    let next = AtomicUsize::new(0);
    let stopped = AtomicBool::new(false);
    let completed = AtomicUsize::new(0);
    let remaining = Arc::new(AtomicUsize::new(jobs.len()));
    std::thread::scope(|scope| -> io::Result<()> {
        let handles: Vec<_> = (0..count_workers)
            .map(|worker| {
                let (next, stopped, owners, remaining, completed) =
                    (&next, &stopped, &owners, &remaining, &completed);
                let path = spool_path(worker);
                let jobs = &jobs;
                scope.spawn(move || -> io::Result<()> {
                    let mut spool = BufWriter::with_capacity(65536, File::create_new(path)?);
                    while !stopped.load(Ordering::Relaxed) {
                        let index = next.fetch_add(1, Ordering::Relaxed);
                        let Some(job) = jobs.get(index) else { break };
                        FAMILY_BUDGET
                            .with(|slot| *slot.borrow_mut() = Some((workers, remaining.clone())));
                        let result = annotate_with_reads(
                            Some((job, &mut spool)),
                            input.to_path_buf(),
                            references.to_path_buf(),
                            proteins.map(Path::to_path_buf),
                            job.output.clone(),
                            backend.clone(),
                            "1".into(),
                            max_intron,
                            minimum_coverage,
                            complete_coverage,
                            flank,
                            fragment_padding,
                            shadow.map(Path::to_path_buf),
                            reads.cloned(),
                            sco_reference.map(str::to_owned),
                            compact,
                        );
                        FAMILY_BUDGET.with(|slot| slot.borrow_mut().take());
                        if let Err(error) = result {
                            stopped.store(true, Ordering::Relaxed);
                            return Err(io::Error::other(format!(
                                "SCO worker failed ({}/{}): {error}",
                                job.sample, job.family
                            )));
                        }
                        owners[index].store(worker, Ordering::Relaxed);
                        let count = completed.fetch_add(1, Ordering::Relaxed) + 1;
                        remaining.fetch_sub(1, Ordering::Relaxed);
                        if count.is_multiple_of(100) || count == jobs.len() {
                            eprintln!("SCO annotation completed {count}/{}", jobs.len());
                        }
                    }
                    spool.flush()
                })
            })
            .collect();
        let mut failure = None;
        for handle in handles {
            let result = handle
                .join()
                .map_err(|_| io::Error::other("SCO annotation worker panicked"))
                .and_then(|r| r);
            if let Err(error) = result {
                failure.get_or_insert(error);
            }
        }
        failure.map_or(Ok(()), Err)
    })?;
    drop(workers_time);
    let merge_time = stage_profile::MERGE.start();
    for dir in [
        "cds",
        "proteins",
        "exons",
        "sco",
        "introns",
        "genes",
        "genes_flanked",
        "supercontigs",
        "unresolved",
    ] {
        fs::create_dir_all(out.join(dir))?;
    }
    let mut merger = Merger::default();
    fs::create_dir_all(out.join("models"))?;
    fs::create_dir_all(out.join("manifest"))?;
    let mut readers = (0..count_workers)
        .map(|i| File::open(spool_path(i)).map(BufReader::new))
        .collect::<io::Result<Vec<_>>>()?;
    for (job, owner) in jobs.iter().zip(owners) {
        let file = readers
            .get_mut(owner.into_inner())
            .ok_or_else(|| io::Error::other("incomplete annotation job"))?;
        table_shards::replay(file, |rel, data| {
            merger.append_table(data, &out.join(rel), rel)
        })?;
        merger.merge_tree(&job.output, out, Path::new(""))?;
    }
    for mut reader in readers {
        if !reader.fill_buf()?.is_empty() {
            return Err(io::Error::other("extra annotation spool data"));
        }
    }
    merger.finish()?;
    drop(merge_time);
    if jobs.is_empty() {
        fs::remove_dir_all(&temporary)?;
        return annotate_with_reads(
            None,
            input.to_path_buf(),
            references.to_path_buf(),
            proteins.map(Path::to_path_buf),
            out.to_path_buf(),
            backend.clone(),
            "1".into(),
            max_intron,
            minimum_coverage,
            complete_coverage,
            flank,
            fragment_padding,
            shadow.map(Path::to_path_buf),
            reads.cloned(),
            sco_reference.map(str::to_owned),
            compact,
        );
    }
    fs::write(out.join("manifest/execution.tsv"), format!("candidate_workers\tthreads_per_candidate\tfamily_workers\tscheduling\n{workers}\t1\t{workers}\tgeneminer2_family_queue_shared_budget\n"))?;
    let cleanup_time = stage_profile::CLEANUP.start();
    fs::remove_dir_all(&temporary)?;
    drop(cleanup_time);
    if jobs
        .iter()
        .map(|j| &j.sample)
        .collect::<BTreeSet<_>>()
        .len()
        > 1
    {
        sco_rebuild::recover(
            out,
            input,
            out,
            workers,
            sco_reference,
            None,
            ModelConfig {
                minimum_coverage,
                complete_coverage,
            },
        )?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tests::temporary_test_directory;

    fn put(root: &Path, name: &str, text: &str) {
        let file = root.join(name);
        fs::create_dir_all(file.parent().unwrap()).unwrap();
        fs::write(file, text).unwrap();
    }

    #[test]
    fn assembly_flags_are_scoped_and_deduplicated_per_family() {
        let root = tempfile::tempdir().unwrap();
        assert!(read_unanchored(root.path()).unwrap().is_empty());
        put(root.path(),"candidate_assembly.tsv",
            "candidate\tassembler_seed_position\tfamily_id\na\t-2\tx\na\t-2\tx\na\t1\ty\nb\t-2\ty\n");
        let flags = read_unanchored(root.path()).unwrap();
        assert_eq!(flags["x"], HashSet::from(["a".to_owned()]));
        assert_eq!(flags["y"], HashSet::from(["b".to_owned()]));
        put(
            root.path(),
            "candidate_assembly.tsv",
            "candidate\tfamily_id\na\tx\n",
        );
        assert!(read_unanchored(root.path()).unwrap().is_empty());
    }

    #[test]
    fn private_directories_move_and_existing_destinations_still_check_conflicts() {
        let root = temporary_test_directory("merge_private");
        let out = root.join("out");
        let job = root.join("job");
        let mut merge = Merger::default();
        for tree in ["gff3", "raw_miniprot", "raw_exonerate"] {
            let leaf = format!("{tree}/sample/family");
            let file = format!("{leaf}/model");
            put(&job, &file, "original");
            merge.merge_tree(&job, &out, Path::new("")).unwrap();
            assert!(!job.join(&leaf).exists());
            assert_eq!(fs::read(out.join(&file)).unwrap(), b"original");
            put(&job, &file, "original");
            put(&job, &format!("{leaf}/second"), "second");
            merge.merge_tree(&job, &out, Path::new("")).unwrap();
            assert_eq!(fs::read(out.join(&leaf).join("second")).unwrap(), b"second");
            put(&job, &file, "different");
            assert!(merge
                .merge_tree(&job, &out, Path::new(""))
                .unwrap_err()
                .to_string()
                .contains("conflicting worker output"));
            assert_eq!(fs::read(out.join(&file)).unwrap(), b"original");
            fs::remove_dir_all(&job).unwrap();
        }
        fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn worker_tables_preserve_headers_order_and_selective_deduplication() {
        let root = temporary_test_directory("merge_tables");
        let out = root.join("out");
        let job = root.join("job");
        let mut merge = Merger::default();
        let long = "a".repeat(20000);
        for sample in ["A", "B"] {
            for table in [
                "manifest/backend.tsv",
                "manifest/reference_translation.tsv",
                "models/gene_models.tsv",
                "sco_masks/f.tsv",
            ] {
                put(&job, table, &format!("header\n{long}\n{sample}\n"));
            }
            put(&job, "manifest/execution.tsv", "ignored\n");
            put(&job, "sco/f.fasta", &format!(">{sample}\nAC\n"));
            merge.merge_tree(&job, &out, Path::new("")).unwrap();
        }
        assert_eq!(merge.tables.len(), 3);
        put(&job, "manifest/backend.tsv", "bad header\n");
        assert!(merge
            .merge_tree(&job, &out, Path::new(""))
            .unwrap_err()
            .to_string()
            .contains("inconsistent worker table header"));
        merge.finish().unwrap();
        for table in ["manifest/backend.tsv", "manifest/reference_translation.tsv"] {
            assert_eq!(
                fs::read_to_string(out.join(table)).unwrap(),
                format!("header\n{long}\nA\nB\n")
            );
        }
        for table in ["models/gene_models.tsv", "sco_masks/f.tsv"] {
            assert_eq!(
                fs::read_to_string(out.join(table)).unwrap(),
                format!("header\n{long}\nA\n{long}\nB\n")
            );
        }
        assert!(!out.join("manifest/execution.tsv").exists());
        assert_eq!(
            fs::read(out.join("sco/f.fasta")).unwrap(),
            b">A\nAC\n>B\nAC\n"
        );
        fs::remove_dir_all(root).unwrap();
    }
}
