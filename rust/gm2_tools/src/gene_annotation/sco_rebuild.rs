//! Replay saved alignments, never invoke an aligner. One backbone per family,
//! chosen over the entire cohort; original candidate DNA is the only base source.
use super::*;
use gm2_tools::gene_annotation::exon_recovery;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

const HEADER: &str = "sample\tfamily_id\tprotein_reference\tlength_nt\tobserved_nt\tmissing_nt\tconflict_nt\tprojected_models\tunmappable_models\tstatus\tcross_reference_models\tcoordinate_conflict_codons\treference_selection\tdominated_models";

#[derive(Default, Copy, Clone)]
pub(super) struct ReadInputs<'a> {
    pub mode: Mode,
    pub audit: Option<&'a Path>,
    pub rescue: Option<&'a Path>,
    pub panel: Option<&'a Path>,
    pub library: Option<&'a Path>,
}
#[derive(Default, Copy, Clone, PartialEq, Eq)]
pub(super) enum Mode {
    #[default]
    P2,
    P3a,
    P3,
    P3c,
    P3d,
}
struct Input {
    sample: String,
    fasta: Option<PathBuf>,
    ids: Vec<(String, String, usize)>,
}
struct Job {
    family: String,
    samples: Vec<Input>,
}

fn invalid(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message.into())
}

// New runs also freeze external protein references here. Older runs without
// their exact protein snapshot fail rather than substitute a new reference.
fn protein_paths(annotation: &Path) -> io::Result<BTreeMap<String, PathBuf>> {
    let mut result = BTreeMap::new();
    let derived = annotation.join("manifest/derived_proteins");
    if derived.is_dir() {
        for path in sorted_directory_paths(&derived)? {
            if let Some(stem) = path.file_stem().and_then(|x| x.to_str()) {
                result.insert(stem.to_owned(), path);
            }
        }
    }
    Ok(result)
}

#[allow(clippy::too_many_arguments)]
pub(super) fn recover(
    annotation: &Path,
    input: &Path,
    out: &Path,
    workers: usize,
    requested: Option<&str>,
    fixed_manifest: Option<&Path>,
    config: ModelConfig,
) -> io::Result<()> {
    recover_with_reads(
        annotation,
        input,
        out,
        workers,
        requested,
        fixed_manifest,
        config,
        ReadInputs::default(),
    )
}

#[allow(clippy::too_many_arguments)]
pub(super) fn recover_with_reads(
    annotation: &Path,
    input: &Path,
    out: &Path,
    workers: usize,
    requested: Option<&str>,
    fixed_manifest: Option<&Path>,
    config: ModelConfig,
    reads: ReadInputs<'_>,
) -> io::Result<()> {
    let load_time = stage_profile::LOAD.start();
    let annotation = fs::canonicalize(annotation)?;
    let input = fs::canonicalize(input)?;
    if out.exists() && fs::canonicalize(out)? != annotation {
        return Err(io::Error::new(
            io::ErrorKind::AlreadyExists,
            "recovery destination already exists",
        ));
    }
    let in_place = out.exists();
    type CachedIds = BTreeMap<(String, String), Vec<(String, String, usize)>>;
    let mut ids: CachedIds = BTreeMap::new();
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_path(annotation.join("manifest/id_map.tsv"))?;
    for record in reader.records() {
        let r = record?;
        ids.entry((r[0].to_owned(), r[1].to_owned()))
            .or_default()
            .push((
                r[2].to_owned(),
                r[3].to_owned(),
                r[4].parse()
                    .map_err(|_| invalid("invalid cached candidate length"))?,
            ));
    }
    let mut excluded = BTreeSet::new();
    let states = annotation.join("manifest/candidate_manifest.tsv");
    if states.is_file() {
        let mut reader = csv::ReaderBuilder::new()
            .delimiter(b'\t')
            .from_path(states)?;
        let header = reader.headers()?.clone();
        let state = header
            .iter()
            .position(|x| x == "state")
            .ok_or_else(|| invalid("cached manifest lacks state"))?;
        for record in reader.records() {
            let r = record?;
            if matches!(
                r.get(state),
                Some(
                    "protein_screen_rejected"
                        | "miniprot_failed"
                        | "exonerate_failed"
                        | "exonerate_rs_failed"
                )
            ) {
                excluded.insert((r[0].to_owned(), r[1].to_owned(), r[2].to_owned()));
            }
        }
    }
    let mut panel = BTreeMap::new();
    if let Some(root) = reads.panel {
        for path in sorted_directory_paths(root)? {
            if let Some(id) = family_id(&path) {
                if panel.insert(id, path).is_some() {
                    return Err(invalid("duplicate family in rescue panel"));
                }
            }
        }
        if panel.is_empty() {
            return Err(invalid("empty rescue panel"));
        }
    }
    let mut jobs: BTreeMap<String, Vec<Input>> = BTreeMap::new();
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
        if let Some(root) = reads.rescue {
            if !root.join(&sample).join("filtered_pe").is_dir() {
                return Err(invalid(format!(
                    "missing rescue read directory for {sample}"
                )));
            }
        }
        let mut present = BTreeSet::new();
        for fasta in sorted_directory_paths(&candidates)? {
            let Some(family) = family_id(&fasta) else {
                continue;
            };
            // No usable protein reference produces no SCO in the original run.
            if !annotation
                .join("sco")
                .join(format!("{family}.fasta"))
                .exists()
            {
                continue;
            }
            present.insert(family.clone());
            jobs.entry(family.clone()).or_default().push(Input {
                sample: sample.clone(),
                fasta: Some(fasta),
                ids: ids
                    .remove(&(sample.clone(), family))
                    .ok_or_else(|| invalid("missing cached ID map for annotated family"))?,
            });
        }
        for family in panel.keys().filter(|f| !present.contains(*f)) {
            jobs.entry(family.clone()).or_default().push(Input {
                sample: sample.clone(),
                fasta: None,
                ids: Vec::new(),
            });
        }
    }
    let jobs: Vec<_> = jobs
        .into_iter()
        .map(|(family, samples)| Job { family, samples })
        .collect();
    let proteins = protein_paths(&annotation)?;
    let mut stops = BTreeSet::new();
    let mut translations = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_path(annotation.join("manifest/reference_translation.tsv"))?;
    for record in translations.records() {
        let r = record?;
        if r.get(11) == Some("1") && r.get(13) == Some("1") {
            stops.insert((r[0].to_owned(), r[2].to_owned()));
        }
    }
    let mut fixed = BTreeMap::new();
    if let Some(path) = fixed_manifest {
        let mut reader = csv::ReaderBuilder::new().delimiter(b'\t').from_path(path)?;
        let header = reader.headers()?.clone();
        let family = header
            .iter()
            .position(|x| x == "family_id")
            .ok_or_else(|| invalid("backbone manifest lacks family_id"))?;
        let reference = header
            .iter()
            .position(|x| x == "protein_reference")
            .ok_or_else(|| invalid("backbone manifest lacks protein_reference"))?;
        for record in reader.records() {
            let r = record?;
            if let Some(old) = fixed.insert(r[family].to_owned(), r[reference].to_owned()) {
                if old != r[reference] {
                    return Err(invalid("inconsistent cohort backbone manifest"));
                }
            }
        }
        if jobs.iter().any(|job| {
            job.samples.iter().any(|s| s.fasta.is_some()) && !fixed.contains_key(&job.family)
        }) {
            return Err(invalid(
                "backbone manifest does not cover every annotated family",
            ));
        }
    }
    // Write to a separate staging area even for in-place cohort normalization.
    let staging = out.join(".sco_rebuild");
    if staging.exists() {
        return Err(io::Error::new(
            io::ErrorKind::AlreadyExists,
            "recovery staging area already exists",
        ));
    }
    fs::create_dir_all(staging.join("sco"))?;
    drop(load_time);
    if reads.mode == Mode::P3d {
        let _scan_time = stage_profile::LIBRARY.start();
        let samples = jobs
            .iter()
            .flat_map(|j| j.samples.iter().map(|s| s.sample.as_str()))
            .collect();
        fs::create_dir_all(staging.join("manifest"))?;
        gm2_tools::gene_annotation::library::prepare(
            reads
                .library
                .ok_or_else(|| invalid("missing library manifest"))?,
            &panel,
            &samples,
            &staging,
            workers,
        )?;
    }
    let rebuild_time = stage_profile::REBUILD.start();
    let rescue_pool = reads.rescue.map(ReadPool::new);
    let audit_pool = if reads.audit == reads.rescue {
        rescue_pool.clone()
    } else {
        reads.audit.map(ReadPool::new)
    };
    let next = AtomicUsize::new(0);
    let completed = AtomicUsize::new(0);
    let rows = Mutex::new(Vec::<(String, String, String, String)>::new());
    std::thread::scope(|scope| -> io::Result<()> {
        let handles: Vec<_> = (0..workers.max(1).min(jobs.len().max(1)))
            .map(|_| {
                scope.spawn(|| -> io::Result<()> {
                    loop {
                        let index = next.fetch_add(1, Ordering::Relaxed);
                        let Some(job) = jobs.get(index) else {
                            break;
                        };
                        let cache_time = stage_profile::CACHE.start();
                        let mut extra_stops = BTreeSet::new();
                        let proteins: BTreeMap<String, String> = if let Some(path) =
                            proteins.get(&job.family)
                        {
                            read_raw_fasta(path)?
                                .into_iter()
                                .map(|(h, s)| (h.split_whitespace().next().unwrap().to_owned(), s))
                                .collect()
                        } else if job.samples.iter().all(|s| s.fasta.is_none())
                            && panel.contains_key(&job.family)
                        {
                            let records = read_raw_fasta(&panel[&job.family])?;
                            let mut derived = BTreeMap::new();
                            for (i, ((header, _), decision)) in records
                                .iter()
                                .zip(select_reference_translations(&records))
                                .enumerate()
                            {
                                let Some(index) = decision.selected_index else {
                                    continue;
                                };
                                let r = &decision.candidates[index];
                                if r.protein.len() < 3 {
                                    continue;
                                }
                                let id = format!(
                                    "{}__auto{}",
                                    safe_identifier(
                                        header.split_whitespace().next().unwrap_or(header)
                                    ),
                                    i + 1
                                );
                                if r.terminal_stop {
                                    extra_stops.insert(id.clone());
                                }
                                derived.insert(id, r.protein.clone());
                            }
                            if derived.is_empty() {
                                return Err(invalid(format!(
                                    "{}: no usable protein for rescue",
                                    job.family
                                )));
                            }
                            derived
                        } else {
                            return Err(invalid(format!(
                                "{}: exact cached reference proteins unavailable",
                                job.family
                            )));
                        };
                        let msa = alignment(&annotation, &job.family, &proteins)?;
                        let lengths = proteins
                            .iter()
                            .map(|(id, s)| (id.clone(), s.len()))
                            .collect::<BTreeMap<_, _>>();
                        let mut sample_models = Vec::new();
                        let mut sample_dna = Vec::new();
                        let mut replay_audit = String::new();
                        for sample in &job.samples {
                            let dna: BTreeMap<_, _> = sample
                                .fasta
                                .as_deref()
                                .map(read_dna_fasta)
                                .transpose()?
                                .unwrap_or_default()
                                .into_iter()
                                .map(|r| {
                                    (r.id.split('|').next_back().unwrap().to_owned(), r.sequence)
                                })
                                .collect();
                            let mut models = Vec::new();
                            let mut skipped = 0;
                            let mut raw_count = 0;
                            let mut rejected = 0;
                            for (internal, candidate, length) in &sample.ids {
                                // Derived padded contigs have no original observed DNA.
                                let Some(sequence) = dna.get(candidate) else {
                                    if internal.starts_with("TSKPAD") {
                                        continue;
                                    }
                                    return Err(invalid(
                                        "original cached candidate missing from DNA input",
                                    ));
                                };
                                if excluded.contains(&(
                                    sample.sample.clone(),
                                    job.family.clone(),
                                    candidate.clone(),
                                )) {
                                    skipped += 1;
                                    continue;
                                }
                                if sequence.len() != *length {
                                    return Err(invalid("cached DNA length mismatch"));
                                }
                                let mini = annotation
                                    .join("raw_miniprot")
                                    .join(&sample.sample)
                                    .join(&job.family)
                                    .join(format!("{internal}.gff3"));
                                let exo = annotation
                                    .join("raw_exonerate")
                                    .join(&sample.sample)
                                    .join(&job.family)
                                    .join(format!("{internal}.vulgar"));
                                let (backend, raw) = if mini.is_file() {
                                    (AnnotationBackend::Miniprot(String::new(), None), mini)
                                } else if exo.is_file() {
                                    (AnnotationBackend::Exonerate, exo)
                                } else {
                                    return Err(invalid(format!(
                                        "{}/{}: expected alignment cache missing for {internal}",
                                        sample.sample, job.family
                                    )));
                                };
                                raw_count += 1;
                                let report = backend.parse(
                                    &fs::read_to_string(raw)?,
                                    internal,
                                    sequence,
                                    &proteins,
                                )?;
                                for mut raw in report.models {
                                    if raw.candidate_id != *internal {
                                        return Err(invalid(
                                            "cached alignment targets unknown candidate",
                                        ));
                                    }
                                    raw.candidate_id = candidate.clone();
                                    match build_gene_model(
                                        &raw,
                                        sequence,
                                        lengths.get(&raw.protein_id).copied(),
                                        config,
                                    ) {
                                        Ok(mut model) => {
                                            model.check_reference(proteins.get(&raw.protein_id));
                                            models.push(model);
                                        }
                                        Err(_) => rejected += 1,
                                    }
                                }
                            }
                            replay_audit.push_str(&format!(
                                "{}\t{}\t{raw_count}\t{skipped}\t{rejected}\t{}\n",
                                sample.sample,
                                job.family,
                                models.len()
                            ));
                            if let Some(root) = audit_pool.as_ref() {
                                audit_chains(
                                    &staging,
                                    root,
                                    &sample.sample,
                                    &job.family,
                                    &models,
                                    &dna,
                                )?;
                            }
                            sample_models.push(models);
                            // Use exactly the candidates eligible for the live pass.
                            let mut dna = dna;
                            let allowed: BTreeSet<_> = sample
                                .ids
                                .iter()
                                .filter(|(internal, id, _)| {
                                    !internal.starts_with("TSKPAD")
                                        && !excluded.contains(&(
                                            sample.sample.clone(),
                                            job.family.clone(),
                                            id.clone(),
                                        ))
                                })
                                .map(|(_, id, _)| id.as_str())
                                .collect();
                            dna.retain(|id, _| allowed.contains(id.as_str()));
                            sample_dna.push(dna);
                        }
                        drop(cache_time);
                        // Candidate names are sample-local; only selection pools models.
                        let cohort = sample_models.iter().flatten();
                        let requested = fixed.get(&job.family).map(String::as_str).or(requested);
                        let (reference, selection) =
                            exon_recovery::choose_reference(cohort, &proteins, requested)
                                .map_err(invalid)?;
                        let mut manifest = String::new();
                        let mut projection = String::new();
                        let mut controls = String::new();
                        let family_path = staging.join("sco").join(format!("{}.fasta", job.family));
                        for ((sample, models), dna) in
                            job.samples.iter().zip(&sample_models).zip(&sample_dna)
                        {
                            let project_time = stage_profile::PROJECT.start();
                            let mut recovered = exon_recovery::reconstruct_checked(
                                models,
                                &proteins,
                                Some(&reference),
                                dna,
                                msa.as_ref(),
                                reads.mode != Mode::P2,
                                matches!(reads.mode, Mode::P3c | Mode::P3d),
                            )
                            .map_err(invalid)?;
                            drop(project_time);
                            recovered.reference_selection = selection;
                            if let Some(root) = rescue_pool.as_ref() {
                                let _rescue_time = stage_profile::RESCUE.start();
                                let report = gm2_tools::gene_annotation::read_rescue::recover_from(
                                    root,
                                    &sample.sample,
                                    &job.family,
                                    &proteins[&reference],
                                    &mut recovered,
                                    matches!(reads.mode, Mode::P3 | Mode::P3c | Mode::P3d),
                                )?;
                                write_rescue(
                                    &staging,
                                    &sample.sample,
                                    &job.family,
                                    sample.fasta.is_some(),
                                    &report,
                                    &recovered,
                                )?;
                            }
                            if reads.mode != Mode::P2 {
                                let _copy_time = stage_profile::COPY.start();
                                gm2_tools::gene_annotation::copy_path::resolve(&mut recovered);
                                write_paths(&staging, &sample.sample, &job.family, &recovered)?;
                            }
                            if let Some(root) = rescue_pool
                                .as_ref()
                                .filter(|_| matches!(reads.mode, Mode::P3c | Mode::P3d))
                            {
                                let _extension_time = stage_profile::EXTEND.start();
                                let pairs = staging
                                    .join("library_pool")
                                    .join(&sample.sample)
                                    .join(format!("{}.pairs", job.family));
                                let extension =
                                    gm2_tools::gene_annotation::read_rescue::extend_from(
                                        root,
                                        &sample.sample,
                                        &job.family,
                                        &proteins[&reference],
                                        &mut recovered,
                                        (reads.mode == Mode::P3d).then_some(pairs.as_path()),
                                    )?;
                                write_extensions(
                                    &staging,
                                    &sample.sample,
                                    &job.family,
                                    &recovered,
                                    &extension,
                                )?;
                            }
                            if extra_stops.contains(&reference)
                                || stops.contains(&(job.family.clone(), reference.clone()))
                            {
                                recovered.append_terminal_stop(models);
                            }
                            let output_time = stage_profile::OUTPUT.start();
                            append_fasta(
                                &family_path,
                                &format!(
                                    "{}|{} reference={} status=reference_coordinate_composite",
                                    sample.sample, job.family, reference
                                ),
                                &recovered.sequence,
                            )?;
                            write_evidence(&staging, &job.family, &sample.sample, &recovered)?;
                            if let Some(alignment) = &msa {
                                write_aligned(
                                    &staging,
                                    &job.family,
                                    &sample.sample,
                                    models,
                                    dna,
                                    alignment,
                                    &recovered,
                                )?;
                            }
                            manifest.push_str(&row(&sample.sample, &job.family, &recovered));
                            for (source, map) in &recovered.maps {
                                projection.push_str(&format!(
                                    "{}\t{}\t{}\t{source}\t{}\t{}\t{}\t{}\n",
                                    sample.sample,
                                    job.family,
                                    reference,
                                    map.status,
                                    map.cost
                                        .map(|x| x.to_string())
                                        .unwrap_or_else(|| "NA".into()),
                                    map.positions.iter().flatten().count(),
                                    map.positions.len()
                                ));
                            }
                            drop(output_time);
                            // Separate backbone selection gains from cross-reference gains.
                            let mut direct =
                                exon_recovery::reconstruct(models, &lengths, Some(&reference))
                                    .map_err(invalid)?;
                            if extra_stops.contains(&reference)
                                || stops.contains(&(job.family.clone(), reference.clone()))
                            {
                                direct.append_terminal_stop(models);
                            }
                            controls.push_str(&format!(
                                "{}\t{}\t{}\t{}\t{}\n",
                                sample.sample,
                                job.family,
                                reference,
                                direct.sequence.len(),
                                direct.sequence.len() - direct.missing_nt - direct.conflict_nt
                            ));
                        }
                        rows.lock().unwrap().push((
                            job.family.clone(),
                            manifest,
                            projection,
                            format!("{controls}\u{0}{replay_audit}"),
                        ));
                        let count = completed.fetch_add(1, Ordering::Relaxed) + 1;
                        if count % 100 == 0 || count == jobs.len() {
                            eprintln!("SCO cache recovery completed {count}/{}", jobs.len());
                        }
                    }
                    Ok(())
                })
            })
            .collect();
        let mut failure = None;
        for h in handles {
            if let Err(e) = h
                .join()
                .map_err(|_| io::Error::other("recovery worker panicked"))
                .and_then(|r| r)
            {
                failure.get_or_insert(e);
            }
        }
        failure.map_or(Ok(()), Err)
    })?;
    drop(rebuild_time);
    let _publication = stage_profile::PUBLISH.start();
    let mut rows = rows.into_inner().unwrap();
    rows.sort_by(|a, b| a.0.cmp(&b.0));
    fs::create_dir_all(staging.join("manifest"))?;
    for (file,header,column) in [("sco_recovery.tsv",HEADER,1),("reference_projection.tsv","sample\tfamily_id\tprotein_reference\tsource_reference\tstatus\talignment_cost\tmapped_residues\tsource_residues",2),("sco_selection_control.tsv","sample\tfamily_id\tprotein_reference\tlength_nt\tdirect_only_observed_nt",3),("sco_replay.tsv","sample\tfamily_id\traw_candidates\tno_raw_candidates\tbuild_rejected\tmodels",4)] {
        let mut writer = BufWriter::new(File::create(staging.join("manifest").join(file))?);
        writeln!(writer,"{header}")?;
        for (_,manifest,projection,other) in &rows {
            let (control,replay) = other.split_once('\0').unwrap();
            writer.write_all(match column {1=>manifest,2=>projection,3=>control,_=>replay}.as_bytes())?;
        }
        writer.flush()?;
    }
    if in_place {
        fs::remove_dir_all(out.join("sco"))?;
    }
    fs::rename(staging.join("sco"), out.join("sco"))?;
    // Per-worker local predictions may have used a different backbone.
    for folder in [
        "exon_fragments",
        "sco_aligned",
        "sco_qc",
        "read_rescue",
        "candidate_scores",
        "sco_copy_qc",
        "sco_extensions",
    ] {
        if in_place && out.join(folder).exists() {
            fs::remove_dir_all(out.join(folder))?;
        }
        if staging.join(folder).exists() {
            fs::rename(staging.join(folder), out.join(folder))?;
        }
    }
    if out.join("sco_masks").exists() {
        fs::remove_dir_all(out.join("sco_masks"))?;
    }
    if staging.join("sco_masks").exists() {
        fs::rename(staging.join("sco_masks"), out.join("sco_masks"))?;
    }
    fs::create_dir_all(out.join("manifest"))?;
    for path in sorted_directory_paths(&staging.join("manifest"))? {
        fs::rename(&path, out.join("manifest").join(path.file_name().unwrap()))?;
    }
    if staging.join("chain_audit").exists() {
        if out.join("chain_audit").exists() {
            fs::remove_dir_all(out.join("chain_audit"))?;
        }
        fs::rename(staging.join("chain_audit"), out.join("chain_audit"))?;
    }
    fs::remove_dir_all(staging)?;
    Ok(())
}

// Recompute read-vetoed chain hypotheses from raw caches. Sequence recovery
// remains independent: a reference-ordered chain is not physical linkage.
fn audit_chains(
    out: &Path,
    root: &ReadPool,
    sample: &str,
    family: &str,
    models: &[GeneModel],
    dna: &BTreeMap<String, String>,
) -> io::Result<()> {
    use gm2_tools::gene_annotation::{chain, reads::PairAudit};
    let contigs = dna
        .iter()
        .map(|(id, s)| (id.clone(), (id.clone(), s.clone())))
        .collect();
    let reads = PairAudit::load_from(Some(root), sample, family, &contigs)?;
    // Production plans chains before global competition; mirror that order.
    let selected = models.to_vec();
    // Exact previous source filter; the new planner is otherwise unchanged.
    let previous: Vec<_> = selected
        .iter()
        .filter(|m| {
            m.state == ModelState::Complete
                || (matches!(
                    m.state,
                    ModelState::TerminalPartial | ModelState::LowCoverage
                ) && !m.qc_flags.iter().any(|f| f == "ambiguous_competitor"))
        })
        .cloned()
        .collect();
    let directory = out.join("chain_audit").join(sample);
    fs::create_dir_all(&directory)?;
    let mut writer = BufWriter::new(File::create(directory.join(format!("{family}.tsv")))?);
    writeln!(writer, "mode\tfamily_id\tprotein_reference\tcontigs\tcovered_aa\tambiguous\tsearch_limited\tpaired_supported_edges\tdiscordant_edges\treads_available\ttotal_pairs\tmembers\tunique_mapped_pairs\tdistinct_cross_contig_pairs")?;
    for (mode, sources) in [("before", &previous), ("after", &selected)] {
        let chains = chain::plan_chains_with_veto(sources, |a, b| reads.edge(a, b).warning());
        if chains.is_empty() {
            writeln!(
                writer,
                "{mode}\t{family}\t.\t0\t0\tfalse\tfalse\t0\t0\t{}\t{}\t.\t{}\t{}",
                reads.available,
                reads.total_pairs,
                reads.unique_mapped_pairs,
                reads.distinct_cross_contig_pairs
            )?;
        }
        for c in chains {
            let mut supported = 0;
            let mut discordant = 0;
            for edge in c.models.windows(2) {
                let evidence = reads.edge(&sources[edge[0]], &sources[edge[1]]);
                supported += usize::from(evidence.concordant >= 2);
                discordant += usize::from(evidence.warning());
            }
            let members = c
                .models
                .iter()
                .map(|&i| sources[i].candidate_id.as_str())
                .collect::<Vec<_>>()
                .join(";");
            writeln!(writer, "{mode}\t{family}\t{}\t{}\t{}\t{}\t{}\t{supported}\t{discordant}\t{}\t{}\t{members}\t{}\t{}", c.protein, c.models.len(), c.covered_aa, c.ambiguous, c.search_limited, reads.available, reads.total_pairs, reads.unique_mapped_pairs, reads.distinct_cross_contig_pairs)?;
        }
    }
    writer.flush()
}

pub(super) fn alignment(
    root: &Path,
    family: &str,
    proteins: &BTreeMap<String, String>,
) -> io::Result<Option<BTreeMap<String, String>>> {
    let path = root
        .join("manifest/protein_alignments")
        .join(format!("{family}.faa"));
    if !path.try_exists()? {
        return Ok(None);
    }
    let mut rows = BTreeMap::new();
    for (header, seq) in read_raw_fasta(&path)? {
        let id = header.split_whitespace().next().unwrap_or_default();
        let row = seq.to_ascii_uppercase();
        if proteins.get(id) != Some(&row.replace('-', ""))
            || rows.insert(id.to_owned(), row).is_some()
        {
            return Err(invalid("protein alignment does not match cached proteins"));
        }
    }
    if rows.len() != proteins.len() {
        return Err(invalid("incomplete protein alignment"));
    }
    Ok(Some(rows))
}

pub(super) fn write_aligned(
    root: &Path,
    family: &str,
    sample: &str,
    models: &[GeneModel],
    dna: &BTreeMap<String, String>,
    msa: &BTreeMap<String, String>,
    recovered: &exon_recovery::ScoSequence,
) -> io::Result<()> {
    let sequence = exon_recovery::aligned_sequence(models, dna, msa, recovered).map_err(invalid)?;
    let dir = root.join("sco_aligned");
    fs::create_dir_all(&dir)?;
    append_fasta(
        &dir.join(format!("{family}.fasta")),
        &format!("{sample}|{family} status=protein_alignment_composite"),
        &sequence,
    )
}

fn write_extensions(
    out: &Path,
    sample: &str,
    family: &str,
    sco: &exon_recovery::ScoSequence,
    e: &gm2_tools::gene_annotation::read_rescue::Extension,
) -> io::Result<()> {
    let dir = out.join("sco_extensions");
    fs::create_dir_all(&dir)?;
    let mut w = BufWriter::new(
        fs::OpenOptions::new()
            .append(true)
            .create(true)
            .open(dir.join(format!("{family}.tsv")))?,
    );
    if w.get_ref().metadata()?.len() == 0 {
        writeln!(w,"sample\tfamily\tsources\tquorum_aa\tchanged_aa\tguide_pairs\tassigned_pairs\tduplicate_pairs\tnew_pairs\tnew_recruited\tmethod\tstart_0\tend_0\tadded_nt\tmin_starts\tdna")?;
    }
    let g = sco
        .copy_path
        .guide
        .as_ref()
        .ok_or_else(|| invalid("missing guide"))?;
    let prefix = format!(
        "{sample}\t{family}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
        g.sources,
        g.consensus.bytes().filter(|b| *b != b'X').count(),
        g.changed,
        e.reference.recruited,
        e.assigned,
        e.duplicate,
        e.library.pairs,
        e.library.recruited
    );
    if e.reference.contigs.is_empty() && e.library.contigs.is_empty() {
        writeln!(w, "{prefix}\t.\t.\t.\t0\t0\t.")?;
    }
    for h in e.reference.contigs.iter().chain(&e.library.contigs) {
        writeln!(
            w,
            "{prefix}\t{}\t{}\t{}\t{}\t{}\t{}",
            h.extension.unwrap(),
            h.start,
            h.start + h.dna.len(),
            h.added,
            h.min_starts,
            h.dna
        )?;
    }
    w.flush()
}

fn write_paths(
    out: &Path,
    sample: &str,
    family: &str,
    sco: &exon_recovery::ScoSequence,
) -> io::Result<()> {
    let dir = out.join("sco_copy_qc");
    fs::create_dir_all(&dir)?;
    let mut w = BufWriter::new(
        fs::OpenOptions::new()
            .create(true)
            .append(true)
            .open(dir.join(format!("{family}.tsv")))?,
    );
    if w.get_ref().metadata()?.len() == 0 {
        write!(w,"sample\tfamily\tgroup_count\taa_0\tgroups_and_codons\tselected_group\tmargin\tadded_nt\tproposed_group\tchosen_starts\trival_starts\tnearby_rival\tcontext_veto")?;
        if sco.copy_path.guide.is_some() {
            write!(w, "\tconsensus_aa\tsupporting_sources\tmapped_sources")?;
        }
        writeln!(w)?;
    }
    let p = &sco.copy_path;
    let prefix = format!("{sample}\t{family}\t{}", p.groups.len());
    if p.sites.is_empty() {
        write!(w, "{prefix}\t.\t.\t.\t0\t0\t.\t0\t0\t0\t0")?;
        if p.guide.is_some() {
            write!(w, "\t.\t0\t0")?;
        }
        writeln!(w)?;
    }
    for h in &p.sites {
        let groups = h
            .choices
            .iter()
            .map(|(g, c)| {
                format!(
                    "{}:{}:{}",
                    g,
                    p.groups[*g].join(","),
                    std::str::from_utf8(c).unwrap()
                )
            })
            .collect::<Vec<_>>()
            .join("|");
        let proposal = h.proposed.map_or_else(|| ".".to_owned(), |g| g.to_string());
        let winner = h.winner.map_or_else(|| ".".to_owned(), |g| g.to_string());
        write!(
            w,
            "{prefix}\t{}\t{groups}\t{winner}\t{}\t{}\t{proposal}\t{}\t{}\t{}\t{}",
            h.pos,
            h.margin,
            h.added,
            h.support[0],
            h.support[1],
            u8::from(h.nearby_rival),
            u8::from(h.context_veto)
        )?;
        if let Some(g) = &p.guide {
            let (support, total) = g.counts[h.pos];
            write!(
                w,
                "\t{}\t{support}\t{total}",
                g.consensus.as_bytes()[h.pos] as char
            )?;
        }
        writeln!(w)?;
    }
    w.flush()
}

fn write_rescue(
    out: &Path,
    sample: &str,
    family: &str,
    had_candidate: bool,
    r: &gm2_tools::gene_annotation::read_rescue::Report,
    sco: &exon_recovery::ScoSequence,
) -> io::Result<()> {
    const RESCUE_HEADER: &str = "sample family_id had_candidate status pairs recruited_pairs branch_tiles start_0 end_0 added_nt min_starts method dna";
    const SCORE_HEADER: &str =
        "sample family_id candidate called_codons reference_matches risk_codons score";
    for (folder, header) in [
        ("read_rescue", RESCUE_HEADER),
        ("candidate_scores", SCORE_HEADER),
    ] {
        let dir = out.join(folder);
        fs::create_dir_all(&dir)?;
        let mut w = BufWriter::new(
            fs::OpenOptions::new()
                .create(true)
                .append(true)
                .open(dir.join(format!("{family}.tsv")))?,
        );
        if w.get_ref().metadata()?.len() == 0 {
            writeln!(w, "{}", header.replace(' ', "\t"))?;
        }
        if folder == "candidate_scores" {
            for (id, c) in &sco.paralog_conflicts.scores {
                writeln!(
                    w,
                    "{sample}\t{family}\t{id}\t{}\t{}\t{}\t{:.2}",
                    c.called, c.matches, c.disputed, c.score
                )?;
            }
        } else {
            let state = if !r.available {
                "no_reads"
            } else if r.contigs.is_empty() {
                "no_addition"
            } else {
                "added"
            };
            let prefix = format!(
                "{sample}\t{family}\t{}\t{state}\t{}\t{}\t{}",
                u8::from(had_candidate),
                r.pairs,
                r.recruited,
                r.rejected_branches
            );
            if r.contigs.is_empty() {
                writeln!(w, "{prefix}\t.\t.\t0\t0\t.\t.")?;
            }
            for c in &r.contigs {
                let method = c.extension.unwrap_or(if c.short {
                    "short_consensus"
                } else {
                    "local_assembly"
                });
                writeln!(
                    w,
                    "{prefix}\t{}\t{}\t{}\t{}\t{method}\t{}",
                    c.start,
                    c.start + c.dna.len(),
                    c.added,
                    c.min_starts,
                    c.dna
                )?;
            }
        }
        w.flush()?;
    }
    Ok(())
}

pub(super) fn write_evidence(
    out: &Path,
    family: &str,
    sample: &str,
    recovered: &exon_recovery::ScoSequence,
) -> io::Result<()> {
    let qc_dir = out.join("sco_qc");
    fs::create_dir_all(&qc_dir)?;
    let mut qc = BufWriter::new(
        fs::OpenOptions::new()
            .create(true)
            .append(true)
            .open(qc_dir.join(format!("{family}.tsv")))?,
    );
    if qc.get_ref().metadata()?.len() == 0 {
        writeln!(qc,"sample\tfamily_id\tbackbone\tmsa_mode\tref_groups\tcomparable_pairs\tflagged_pairs\tall_differing_aa_0\tstatus\tcandidate_a\tcandidate_b\tstart_aa_0\tend_aa_0\tshared_codons\tnt_differences\taa_differences\tdiffering_aa_0")?;
    }
    let mode = if recovered.msa_supplied {
        "supplied"
    } else {
        "star"
    };
    let prefix = format!(
        "{sample}\t{family}\t{}\t{mode}\t{}",
        recovered.reference, recovered.msa_groups
    );
    let flags = &recovered.paralog_conflicts;
    let all = flags
        .positions
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",");
    let prefix = format!(
        "{prefix}\t{}\t{}\t{all}",
        flags.comparable_pairs, flags.flagged_pairs
    );
    if flags.examples.is_empty() {
        let status = if flags.comparable_pairs == 0 {
            "no_comparable_pair"
        } else {
            "no_flag"
        };
        writeln!(qc, "{prefix}\t{status}\t.\t.\t.\t.\t.\t.\t.\t.")?;
    }
    for c in &flags.examples {
        let coords = c
            .aa_differences
            .iter()
            .map(usize::to_string)
            .collect::<Vec<_>>()
            .join(",");
        writeln!(
            qc,
            "{prefix}\tpossible_paralog\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{coords}",
            c.first,
            c.second,
            c.start,
            c.end,
            c.shared,
            c.nt_differences,
            c.aa_differences.len()
        )?;
    }
    qc.flush()?;
    if !recovered.local_fragments.is_empty() {
        let dir = out.join("exon_fragments");
        fs::create_dir_all(&dir)?;
        let mut audit = fs::OpenOptions::new()
            .append(true)
            .create(true)
            .open(dir.join(format!("{family}.tsv")))?;
        if audit.metadata()?.len() == 0 {
            writeln!(audit, "sample\tfamily_id\tfragment\tcandidate\tstrand\tsource_start_0\tsource_end_0\tprotein_reference\tstart_aa_0\tend_aa_0\tconflict_nt\tmethod\tleft_anchor_aa\tright_anchor_aa\tsupport_id")?;
        }
        let fasta = dir.join(format!("{family}.fasta"));
        let mut records = Vec::new();
        for (number, hit) in recovered.local_fragments.iter().enumerate() {
            let id = format!("local_{}", number + 1);
            let masked = recovered.sequence[hit.target.start * 3..hit.target.end * 3]
                .matches('N')
                .count();
            writeln!(
                audit,
                "{sample}\t{family}\t{id}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{masked}\t{}\t{}\t{}\t{}",
                hit.candidate,
                hit.strand.as_char(),
                hit.source.start,
                hit.source.end,
                recovered.reference,
                hit.target.start,
                hit.target.end,
                hit.method,
                hit.left_anchor_aa,
                hit.right_anchor_aa,
                hit.support_id.as_deref().unwrap_or("")
            )?;
            records.push((
                format!("{sample}|{family}|{id} status=local_coding_evidence"),
                hit.dna.as_str(),
            ));
        }
        append_fasta_records(&fasta, records)?;
    }
    let directory = out.join("sco_masks");
    fs::create_dir_all(&directory)?;
    let path = directory.join(format!("{family}.tsv"));
    let mut writer = fs::OpenOptions::new()
        .append(true)
        .create(true)
        .open(path)?;
    if writer.metadata()?.len() == 0 {
        writeln!(writer, "sample\tfamily_id\tstart_0\tend_0\treason")?;
    }
    for interval in &recovered.mask_intervals {
        writeln!(
            writer,
            "{sample}\t{family}\t{}\t{}\t{}",
            interval.start, interval.end, interval.reason
        )?;
    }
    Ok(())
}

pub(super) fn row(sample: &str, family: &str, recovered: &exon_recovery::ScoSequence) -> String {
    format!("{sample}\t{family}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\treference_coordinate_composite\t{}\t{}\t{}\t{}\n",recovered.reference,recovered.sequence.len(),recovered.sequence.len()-recovered.missing_nt-recovered.conflict_nt,recovered.missing_nt,recovered.conflict_nt,recovered.projected_models,recovered.unmappable_models,recovered.cross_reference_models,recovered.coordinate_conflict_codons,recovered.reference_selection,recovered.dominated_models)
}

pub(super) const fn header() -> &'static str {
    HEADER
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn replay_uses_one_cohort_backbone_without_running_an_aligner() {
        let root = super::super::tests::temporary_test_directory("sco_cohort_replay");
        let input = root.join("input");
        let cached = root.join("cached");
        fs::create_dir_all(cached.join("manifest/derived_proteins")).unwrap();
        fs::create_dir_all(cached.join("sco")).unwrap();
        fs::write(cached.join("sco/fam.fasta"), ">old\nNNN\n").unwrap();
        fs::write(
            cached.join("manifest/derived_proteins/fam.faa"),
            // Each partial peptide must have one position on the backbone.
            ">p1\nAAAAGGGGGG\n>p2\nAAAAGGGGGG\n",
        )
        .unwrap();
        let mut ids =
            String::from("sample\tfamily_id\tinternal_candidate\tcandidate\tsequence_length\n");
        for (sample, protein, start, end) in [("A", "p1", 0, 4), ("B", "p2", 4, 10)] {
            let dna = if start == 0 { "GCT" } else { "GGT" }.repeat(end - start);
            fs::create_dir_all(input.join(format!("samples/{sample}/candidates"))).unwrap();
            fs::write(
                input.join(format!("samples/{sample}/candidates/fam.fasta")),
                format!(">{sample}|fam|candidate_1\n{dna}\n"),
            )
            .unwrap();
            let raw = cached.join(format!("raw_exonerate/{sample}/fam"));
            fs::create_dir_all(&raw).unwrap();
            fs::write(
                raw.join("TSK000001.vulgar"),
                format!(
                    "vulgar: {protein} {start} {end} . TSK000001 0 {} + 100 M {} {}\n",
                    dna.len(),
                    end - start,
                    dna.len()
                ),
            )
            .unwrap();
            ids.push_str(&format!(
                "{sample}\tfam\tTSK000001\tcandidate_1\t{}\n",
                dna.len()
            ));
        }
        fs::write(cached.join("manifest/id_map.tsv"), ids).unwrap();
        fs::write(cached.join("manifest/reference_translation.tsv"),"family_id\treference_sequence\tprotein_id\tsource\tstrand\tframe\tnucleotide_length\tamino_acid_length\tinternal_stops\tambiguous_amino_acids\tstarts_with_methionine\tterminal_stop\tselection_score\tselected\tstatus\n").unwrap();
        let protected = root.join("validated");
        let replay = |out: &Path| {
            super::super::replay_guard::replay(
                &cached,
                &input,
                out,
                1,
                None,
                None,
                ModelConfig::default(),
                ReadInputs::default(),
            )
        };
        super::super::replay_guard::seal(&cached, &input).unwrap();
        assert!(replay(&cached).is_err());
        assert_eq!(
            fs::read_to_string(cached.join("sco/fam.fasta")).unwrap(),
            ">old\nNNN\n"
        );
        for key in [
            "samples/A/candidates/fam.fasta",
            "raw_exonerate/B/fam/TSK000001.vulgar",
            "manifest/derived_proteins/fam.faa",
            "manifest/id_map.tsv",
        ] {
            let path = if key.starts_with("samples/") {
                input.join(key)
            } else {
                cached.join(key)
            };
            let original = fs::read(&path).unwrap();
            let modified = fs::metadata(&path).unwrap().modified().unwrap();
            let mut changed = original.clone();
            changed.push(b'X');
            fs::write(&path, changed).unwrap();
            assert!(replay(&protected)
                .unwrap_err()
                .to_string()
                .contains("changed SCO cache input"));
            assert!(!protected.exists());
            fs::write(&path, original).unwrap();
            fs::File::options()
                .write(true)
                .open(&path)
                .unwrap()
                .set_modified(modified)
                .unwrap();
        }
        replay(&protected).unwrap();
        assert!(replay(&protected).is_err());
        assert_eq!(
            read_raw_fasta(&protected.join("sco/fam.fasta"))
                .unwrap()
                .len(),
            2
        );
        fs::rename(input.join("samples/B"), root.join("B")).unwrap();
        replay(&root.join("subset")).unwrap();
        assert_eq!(
            read_raw_fasta(&root.join("subset/sco/fam.fasta"))
                .unwrap()
                .len(),
            1
        );
        fs::rename(input.join("samples/A"), root.join("A")).unwrap();
        assert!(replay(&root.join("empty")).is_err());
        assert!(!root.join("empty").exists());
        for sample in ["A", "B"] {
            fs::rename(root.join(sample), input.join("samples").join(sample)).unwrap();
        }
        for workers in [1, 3] {
            let out = root.join(format!("recovery{workers}"));
            recover(
                &cached,
                &input,
                &out,
                workers,
                None,
                None,
                ModelConfig::default(),
            )
            .unwrap();
            let fasta = read_raw_fasta(&out.join("sco/fam.fasta")).unwrap();
            assert_eq!(fasta.len(), 2);
            assert!(fasta
                .iter()
                .all(|(h, s)| h.contains("reference=p2") && s.len() == 30));
            assert_eq!(fasta[0].1, format!("{}{}", "GCT".repeat(4), "N".repeat(18)));
            assert_eq!(fasta[1].1, format!("{}{}", "N".repeat(12), "GGT".repeat(6)));
        }
        assert_eq!(
            fs::read(root.join("recovery1/manifest/sco_recovery.tsv")).unwrap(),
            fs::read(root.join("recovery3/manifest/sco_recovery.tsv")).unwrap()
        );
        let audited = root.join("read_audited");
        recover_with_reads(
            &cached,
            &input,
            &audited,
            2,
            None,
            None,
            ModelConfig::default(),
            ReadInputs {
                audit: Some(&root),
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(
            fs::read(audited.join("sco/fam.fasta")).unwrap(),
            fs::read(root.join("recovery1/sco/fam.fasta")).unwrap()
        );
        for sample in ["A", "B"] {
            let text =
                fs::read_to_string(audited.join(format!("chain_audit/{sample}/fam.tsv"))).unwrap();
            assert_eq!(text.lines().count(), 3);
            assert!(text.contains("reads_available"));
            assert!(text.contains("false\t0\t.\t0\t0"));
        }
        // Each sample gets one row, even with an empty read pool. The
        // direct-model control must not append a second QC record.
        let pools = root.join("pools");
        for sample in ["A", "B"] {
            fs::create_dir_all(pools.join(sample).join("filtered_pe")).unwrap();
        }
        for mode in [Mode::P3a, Mode::P3] {
            let dest = root.join(if mode == Mode::P3a {
                "path_only"
            } else {
                "adaptive"
            });
            super::super::replay_guard::replay(
                &cached,
                &input,
                &dest,
                2,
                None,
                None,
                ModelConfig::default(),
                ReadInputs {
                    mode,
                    rescue: Some(&pools),
                    ..Default::default()
                },
            )
            .unwrap();
            let qc = fs::read_to_string(dest.join("sco_copy_qc/fam.tsv")).unwrap();
            assert_eq!(qc.lines().count(), 3);
            assert!(qc.lines().all(|row| row.split('\t').count() == 13));
            assert_eq!(
                fs::read(dest.join("sco/fam.fasta")).unwrap(),
                fs::read(root.join("recovery1/sco/fam.fasta")).unwrap()
            );
        }
        let frozen = root.join("frozen.tsv");
        fs::write(&frozen, "family_id\tprotein_reference\nfam\tp1\n").unwrap();
        let out = root.join("frozen");
        recover(
            &cached,
            &input,
            &out,
            2,
            None,
            Some(&frozen),
            ModelConfig::default(),
        )
        .unwrap();
        assert!(read_raw_fasta(&out.join("sco/fam.fasta"))
            .unwrap()
            .iter()
            .all(|(h, _)| h.contains("reference=p1")));
        fs::remove_file(cached.join("raw_exonerate/A/fam/TSK000001.vulgar")).unwrap();
        assert!(recover(
            &cached,
            &input,
            &root.join("missing"),
            1,
            None,
            None,
            ModelConfig::default()
        )
        .is_err());
        fs::remove_dir_all(root).unwrap();
    }
}
