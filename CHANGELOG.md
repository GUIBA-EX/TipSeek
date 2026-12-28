# Changelog

## v1.8.5 — Offline HTML reports and sample heatmaps

- Use `tipseek report -i RUN_DIR -o report.html` to summarize existing workflow outputs in a single interactive file. See the [report guide](docs/en/report.md) for supported tables, metric definitions and privacy considerations.
- Explore sample-by-locus heatmaps, shared loci, flank retention and SCO cutoffs. Use `--compare` with Standard input and Sensitive output to compare matched records. Export matrices, locus lists and visible heatmaps offline.
- The report reads completed results without changing the analysis files. Recovery algorithms, worker allocation and existing output formats are unchanged from v1.8.4.

## v1.8.4 — Runnable examples and bilingual workflow guides

- Start with [three offline examples](examples/README.md) for UCE, Gene and Exon/SCO. They include synthetic paired reads, references and expected files. The Exon/SCO example requires miniprot 0.18-r281.
- Browse all ten workflows in [English](docs/en/index.md) or [中文](docs/zh/index.md). The detailed guides, figures and command reference remain at their existing paths.
- The [Linux packaging script](docs/development/release.md) tests the unpacked archive, including V5, V4 and individual miniprot calls. CI checks documentation and runs the examples. No changes to algorithms, CLI parameters, worker allocation or output formats.

## v1.8.3 — Faster Exon annotation with miniprot Batch V5

- Batch V5 reuses sorted protein seeds within a family batch. Target seeds are reused only for the same candidate, strand and exact interval. Refinement joins matching seed groups and preserves the original occurrence cutoff, anchor ordering and scoring.
- The Linux package includes both V5 and V4. Automatic discovery retries a failed V5 batch with V4 before falling back to individual miniprot calls. Set `TIPSEEK_MINIPROT_BATCH=off` to disable batching. The family queue and worker budget are unchanged.
- `TIPSEEK_EXON_PROFILE=1` reports anchor generation, chaining, refinement, dynamic programming and final ranking, plus cache hits and fallback counts. Source builds support optional LTO, local CPU tuning and GCC profile-guided optimization. The distributed build uses portable defaults.
- In three interleaved comparisons on 7,006 HX50 families, median Exon time fell from 50.06 to 44.10 seconds. Raw alignments, GFF3, models, coordinates, CDS, proteins and both SCO modes matched v1.8.2 byte for byte. Runtime logs and metadata varied.

## v1.8.2 — Lower peak memory during MainFilter index construction

- MainFilter V4 stores temporary k-mer and reference ID pairs in six bytes when the shard prefix leaves at most 48 bits. Wider pairs keep the 64-bit or 128-bit representation.
- Shards reuse a sorting buffer. The builder encodes the bucket directory in small groups and writes it in v7 order after the records and multi-hit lists.
- Gene and Exon runs with `--workflow-profile` report index stage times and cumulative peak process RSS in `performance/mainfilter.tsv`. Direct `MainFilterNew` calls support `TIPSEEK_MAINFILTER_PROFILE=1`.
- Existing v7 dictionaries remain compatible in both directions. Longer k-mers keep their previous format. Worker allocation, read pairing, biological criteria and storage defaults remain unchanged.

## v1.8.1 — Lower SCO memory use and fewer temporary Exon files

- Standard and Sensitive replay store candidate IDs together by sample and family. They index names only where a rejection needs to be checked. Existing Exon runs can be reused without conversion.
- Parallel Exon annotation groups 21 temporary tables into one stream per worker and merges them in the original family order. Tables larger than 1 MiB fall back to individual files.
- Add `--workflow-profile` to Gene, Exon, UCE extraction or SCO replay to write stage timings, memory, storage, cache counters and a summary under `performance/`. Existing profile outputs remain available.
- Worker allocation, biological criteria and output formats are unchanged. Individual annotation files and TSA remain supported, along with GM2, TSR and paired FASTQ read evidence.

## v1.8.0 — Workflow commands and layered help

- Start a workflow with `gene`, `exon`, `uce`, `profile` or `its2`. The `uce` shortcut stops after extraction. The original `--assembly-mode uce` workflow still includes combining loci and building a tree.
- Use `tipseek help COMMAND` for inputs and common options, or `tipseek COMMAND --help-all` for advanced options and their original names. Help works without installed analysis components.
- `sco --sensitive` selects the existing Sensitive replay and still requires `--panel` and `--library`. `its2` requires an explicit host or symbiont choice.
- ITS2 now finds the packaged `main_assembler-rust` executable and still honors `main_assembler` in custom component directories.
- Existing stage chains, worker allocation, storage defaults and biological thresholds are unchanged.

## v1.7.15 — Lower memory use in Exon annotation

- Batch V4 groups up to 128 accepted targets per family after protein screening. An inverted index identifies queries with shared seeds on sparse targets. Each target retains independent scoring, ranking and GFF3 numbering.
- Exon workers share assembly flags parsed once per sample, read candidate and reference files directly, and create temporary directories on demand. The protein screen uses contiguous triplet storage and reusable translation buffers.
- Set `TIPSEEK_EXON_PROFILE=1` to inspect screening, batch calls, fallback counts and V4 helper timings.
- Worker allocation, biological thresholds, output formats and CLI defaults are unchanged. V3, V2 and explicit V1 helpers remain compatible. Failed or incomplete batches retry individually. Set `TIPSEEK_MINIPROT_BATCH=off` to disable batching.

## v1.7.14 — Faster Gene and Exon assembly

- Assembler P1 streams edges directly into the graph and uses 64-bit rolling windows through k = 32. Larger k values use 128-bit windows.
- Automatic k selection chooses which side to index based on the number of read and reference windows. Reference projection reuses normalized sequences.
- The assembler resolves seed ties by first read and numeric k-mer, reconstructs exact node ranks for traces, sorts depth values once and reuses traversal buffers.
- Sample scheduling, assembly decisions, file formats and the dedicated UCE assembler are unchanged. PGO remains optional.

## v1.7.13 — Faster Gene and Exon assembly

- The Gene and Exon assembler sorts only newly discovered k-mers per read. It counts each destination once per read and retains all incoming edges and the original seed ordering.
- Compact nodes use 16 bytes of metadata on x86-64. Loci that exceed the compact bounds automatically use native-width ranks and the original sorted-edge algorithm.
- Sample scheduling, assembly rules, file formats and the dedicated UCE assembler are unchanged.
- The [optional PGO trainer](docs/development/pgo.md#gene-and-exon-assembly) can use an independent filtered sample. The Linux release uses the ordinary optimized build without PGO.

## v1.7.12 — MainFilter V3 P1

- MainFilter generates eight overlapping 21-mers per batch on AVX-512 VBMI/BW/DQ CPUs at stride four. Paired queries receive the permuted keys directly. The v7 dictionary and existing CPU fallbacks remain compatible.
- MainFilter, UCE and SCO library recruitment share a gzip reader. Native Linux builds with ISA-L headers can load libisal.so.2 at runtime. Set `TIPSEEK_DISABLE_ISAL=1` to use the previous backend.
- All workspace packages now require Rust 1.100.1. An optional [PGO build script](docs/development/pgo.md) trains selected executables in an isolated directory.
- Resolve the launcher symlink before looking up component binaries on macOS.

## v1.7.11 — Faster read recruitment with MainFilter V3

MainFilter V3 accelerates read recruitment without changing the command line, worker allocation, k-mer sampling positions or biological decision rules.

- The v7 dictionary uses 64-bit bucket bitmaps to reject more misses before reading packed records. Each candidate still requires an exact key match.
- Paired FASTQ filtering with GM2 or TSR output, step 4 and no fallback k batches up to eight pairs according to the number of eligible queries. Results retain input order. AVX2 is optional.
- For k from 16 through 32, TipSeek automatically rebuilds older dictionaries on first use. Allow additional space for the new index. Use separate cache directories if switching between releases. Longer keys retain the v4 format.
- Development and release builds use Rust 1.100.1. The minimum supported Rust version remains 1.87.

## v1.7.10 — Faster Exon annotation with miniprot Batch V3

TipSeek v1.7.10 automatically uses the bundled miniprot Batch V3 helper for Exon annotation with miniprot 0.18-r281. Existing commands and worker allocation remain unchanged.

- Each worker submits up to 128 candidates per batch. The helper reuses buffers for both strands and assigns compact IDs to protein seeds. Each candidate retains independent scoring, ranking and GFF3 numbering.
- Protein screening uses indexed triplets and checks the complete peptide window. TipSeek validates each batch response before reading individual records from a shared buffer.
- V2 and explicitly selected V1 helpers retain the 64-candidate limit. Failed or incomplete batches retry individually. Set `TIPSEEK_MINIPROT_BATCH=off` to disable batching.

## v1.7.9 — Faster SCO reconstruction with Read Rescue V2

Read Rescue V2 runs automatically in Standard and Sensitive. Existing commands, worker allocation and biological decision rules are unchanged.

- Share six-frame translations and batch five-residue seed lookups across strict and adaptive recovery. Each pass still evaluates competing hits independently.
- Reuse read buffers and compare complete ordered mate sequences for duplicate detection.
- Sensitive reuses reads and translations after copy resolution and checks them against the updated mask. If the replay data exceed 2 MiB per sample and family, it streams the full family again. Keep the original read files available.
- This in-memory reuse is independent of the optional whole-library cache introduced in v1.7.8. TSR, GM2, FASTQ and gzipped FASTQ remain supported.

## v1.7.8 — Faster whole-library recruitment for SCO Sensitive

TipSeek 1.7.8 speeds up whole-library recruitment in SCO Sensitive. Worker allocation, the 19-mer sampling rule and cross-family conflict checks are unchanged.

- Reuse FASTQ buffers and batch exact seed lookups. Compatible x86-64 CPUs use AVX2 and BMI2 automatically. Other CPUs retain scalar scanning.
- To reuse recruited pairs across runs, set `export TIPSEEK_LIBRARY_CACHE="$PWD/library_cache"` before running Sensitive. This optional cache is off by default and independent of the protein projection cache. Standard does not use it.
- Choose a private, writable directory outside the run. Each compressed file contains ordered sample sequences. Keep the original FASTQ files. Input checks use filesystem metadata. Missing or damaged cache entries trigger a fresh scan.
- Set `TIPSEEK_SCO_PROFILE=1` to report sample-level hits and misses. Use `unset TIPSEEK_LIBRARY_CACHE` to disable reuse.

## v1.7.7 — Faster Exon annotation with miniprot Batch V2

TipSeek 1.7.7 automatically detects the bundled Batch V2 helper when Exon uses miniprot 0.18-r281. Install miniprot separately and keep the extracted `cli/` and `optional/` directories together.

- Stream candidate DNA to the helper without temporary batch FASTA files.
- Parse reference proteins and sort their seeds once per batch. Reuse the mapping workspace and output buffers while preserving independent candidate ranking, GFF3 numbering and the existing worker budget.
- Retry incomplete or failed batches individually. Padded joins and shadow validation retain individual calls.
- Set `TIPSEEK_MINIPROT_BATCH=off` to disable batching. An explicit path can select a compatible V1 or V2 helper. Run `unset TIPSEEK_MINIPROT_BATCH` to restore automatic discovery.

## v1.7.6 — Faster protein projection in Exon and SCO

TipSeek 1.7.6 reduces the time and memory needed to project reference proteins onto a shared backbone. Existing commands, worker allocation and biological selection rules are unchanged.

- Tighten the alignment band and reuse rolling score buffers while preserving ambiguity checks across all optimal paths and the existing resource limits.
- Share reference coordinates across samples within each SCO family. Sample-specific evidence and bridge checks remain independent.
- Optionally reuse projections across commands. Set `export TIPSEEK_PROJECTION_CACHE="$PWD/projection_cache"` before Exon and SCO. Choose a trusted, writable directory outside the run and output directories. The disk cache is off by default.
- Recompute missing or invalid entries. Set `TIPSEEK_EXON_PROFILE=1` or `TIPSEEK_SCO_PROFILE=1` to report memory hits, disk hits, misses and errors.

## v1.7.5 — Compact Exon annotation storage with TSA

TipSeek 1.7.5 adds optional TSA storage for Exon runs. Existing commands, worker allocation and SCO presets are unchanged.

- Add `--annotation-storage tsa` to group normalized GFF3, raw alignments and backend logs by sample and family. The default `files` layout remains available for tools that read individual files.
- Run Standard or Sensitive directly from either layout. Keep the original annotation directory and its replay manifest together.
- Use `cli/tipseek export-annotation --run exon_output -o new_directory` to restore individual files. Limit the export with `--sample`, `--family` or `--type gff3|raw|all`.
- Check archive integrity on read and publish an export only after all selected records have been restored.

## v1.7.4 — Faster Exon output merging and lower SCO memory use

TipSeek 1.7.4 keeps the existing commands, worker allocation, annotation models and SCO presets. Both Standard and Sensitive can reuse v1.7.3 annotation caches.

- Move private GFF3 and raw alignment directories as a unit. When directories overlap, check individual files for conflicts.
- Buffer shared TSV output, check headers and preserve sample and family order.
- Stream the SCO cache manifest during creation and validation. Replay checks paths, file sizes and modification times and rejects interrupted manifests.
- Set `TIPSEEK_EXON_PROFILE=1` or `TIPSEEK_SCO_PROFILE=1` to report stage timings on standard error. Timings are off by default.

## v1.7.3 — Compact read storage for Gene, Exon and SCO

TipSeek 1.7.3 adds opt-in TSR v1 storage for paired FASTQ. GM2 remains the default. Existing sample scheduling, process allocation, filtering rules and SCO presets stay the same.

- Add `--read-storage tsr` to Gene or Exon runs. MainFilter stores each sample’s paired sequences, qualities and family assignments in `filtered_pe/reads.tsr`. Refilter stores its decisions in `filtered/reads.keep`.
- Assembly uses both files directly. Run `tipseek export-fastq --sample RUN/SAMPLE -o NEW_DIR` to write selected reads with GM2-style identifiers.
- Exon annotation and both SCO modes read the full first-pass evidence from TSR or the existing paired GM2 and FASTQ files. Sensitive still scans the original paired library.
- Keep both files until assembly and any FASTQ export finish. Retain `filtered_pe/` for SCO recovery. See the [storage guide](docs/filter_EN.md) and [TSR v1 format](docs/development/tsr-v1.md).

### Release checks

The UCE scheduler test now covers full and memory-limited CPU budgets on shared runners. The lockfile replaces withdrawn releases of `pin-project-lite` and `serde_core`. CI compares TSR and GM2 on paired-read fixtures.

## v1.7.2 — Faster Refilter for Gene and Exon

TipSeek 1.7.2 adopts the validated Refilter implementation as the default. Existing commands, process allocation, filtering thresholds and paired-read rules stay the same.

- Count retained bases during the first pass and move files directly into place when no further filtering is needed. The standalone `--keep-temporaries` option preserves intermediate files.
- Reuse GM2 decoding buffers and format read identifiers only for records that reach the output.
- Build both strand indexes together for k up to 64. Windows of up to 11 bases use an exact two-bit direction table.
- Set `TIPSEEK_REFILTER_PROFILE=1` to print cumulative worker seconds for each stage to standard error. Profiling is off by default.

## v1.7.1 — Faster Gene and Exon assembly

TipSeek 1.7.1 freezes the optimized reference assembler for Gene and Exon workflows. Existing commands use it automatically. Sample scheduling, `-p`, candidate ordering and output formats stay the same. UCE assembly, miniprot annotation and the Standard and Sensitive SCO presets are unchanged.

- The assembler encodes both DNA strands in one pass and stores observed edges in the graph nodes. It uses 64-bit keys for k up to 32 and 128-bit keys for larger k.
- Automatic k selection shares counts across strands. Without a persistent reference cache, the assembler projects reference evidence directly onto the read graph.
- Seed lookup and traversal use a shared rank index and observed edges. Read support still requires an exact sequence match.
- Set `TIPSEEK_ASSEMBLER_PROFILE=1` to report eight stage timings per assembly process on standard error. Leave it unset for normal runs.

## v1.7.0 — Faster read filtering and optional miniprot batching

- MainFilter now shares a compact read-only index across sample processes for k-mer lengths of 16–32. Existing dictionaries in this range rebuild on first use. Single-sample gene and Exon runs skip a separate index preparation step.
- With `-s 4`, MainFilter groups lookups for eligible short reads and uses AVX2 when available. Other CPUs retain a scalar path. The process allocation and meaning of `-p` stay the same.
- Exon can now batch up to 64 candidates per family worker with miniprot 0.18-r281. Each candidate keeps its own index, ranking and GFF3 identifiers. Failed batches retry individually. Standard and Sensitive SCO recovery are unchanged.

## v1.6.13 — Standard and Sensitive SCO recovery

- Run `tipseek sco --run exon_out -o sco_out` to replay an existing Exon analysis with Standard. Keep the original family read directories. The command creates a new result directory without invoking an aligner.
- Select `--mode sensitive --panel DIR --library TSV` for multi-reference protein checks and recruitment from the complete paired library. Inspect conflicts before using newly recovered sites.
- Freeze Standard at the previously tested P3 algorithm and Sensitive at P3-C+D. The component `gene_workflow recover-sco` retains legacy aliases and the historical default for existing scripts. The original Exon annotation step is unchanged.
- Record mode, panel use and library use in `manifest/sco_mode.tsv`. Check the packaged CLI against both legacy modes with `python3 scripts/check_distribution.py`.
- Use paths, sizes and modification times for workflow input and output inventories. Metadata checks can miss edits that preserve size and timestamp. Start a new analysis directory for workflows from earlier versions.

### SCO improvements since the previous release

- Add optional secondary read recruitment, local overlap assembly, short coding consensus and candidate confidence scores to `gene_workflow recover-sco`.
- Use multi-reference protein columns and splice-supported short fragments to supplement missing SCO codons. Report divergent candidate pairs under `sco_qc/` without removing sequence.
- Extend coding fragments across candidates with exact 21 nt overlaps and restore short, uniquely aligned protein intervals with observed flanking codons. Report the supporting candidate or protein per fragment.
- Recover missing codons from agreeing overlaps and short internal gaps. Report both anchors and the recovery method per fragment. Translate each frame once during local search.
- Recover local coding fragments in six frames, mask ambiguous peptide placements and project coding evidence onto optional aligned protein references. See [validation](docs/development/exon-fragment-validation.md).
- Export unvalidated exon scaffolds across long gaps with configurable N padding, source coordinates and separate FASTA files.

## v1.6.12 — Resumable UCE extraction and resource reporting

- Resume native UCE `filter assemble` at sample boundaries after a failure, interruption or sample-table append. Verify completed samples and preserve partial data before retrying.
- Store downstream run records separately. Permit new notes while protecting registered results and checking for unexpected UCE FASTA files.
- Schedule jobs with optional `--memory 6G`, share the fallback probe index and skip unnecessary directory scans when profiling is off.
- Add sample recovery summaries, optional `--uce-flank-stats`, and separate process peak and sampled tree RSS measurements with `--workflow-profile`.
- Run `python3 scripts/check_distribution.py` after building. Compare synthetic runtime and output bytes with `python3 scripts/benchmark_uce_workflow.py /path/to/previous/tipseek`.

## v1.6.11 — Reliable recovery and reproducible workflows

- Require distinct R1 and R2 files for UCE extraction. Single-end gene inputs keep their existing behavior.
- Verify completed outputs before reuse and refuse unsupported standalone resume requests. A workflow interrupted during extraction leaves a running record, which blocks reuse.
- Protect original annotations by publishing manual SCO replays to a new directory. Check the candidate DNA, cached proteins, alignment files and annotation metadata by path, size and modification time.
- Report the workspace version in the CLI, run manifests and SBOM. Add Linux and Apple silicon distribution checks with a fixed UCE sequence baseline.

## v1.6.10 — ITS2 evidence and simpler profiling

Released 2026-10-18.

- Add host/symbiont ITS2 recovery with linked-read recruitment, read-context graph paths, quality-aware candidate comparison and conservative phasing; retain unresolved candidates and report reference spans and source ambiguity.
- Reduce alignment memory with rolling score rows and compact traceback, preserving the full-matrix results.
- Keep only copy mode, group map and decoy as profiling-specific options. Use validated defaults, Themisto from PATH and the common reference cache option; reject removed options.
- Reuse shared profiling indices across output directories and invalidate them when reference inputs change.
- Validate parameter simplification on three real WGS samples in both modes; see [results and scope](docs/development/profiling-parameter-validation.md).

## v1.6.9 — Reliable mitochondrial rescue and simpler defaults

Released 2026-10-18.

- Use the shared `-r` option for mito GenBank references; retain the legacy alias and automatic workflow defaults.
- Preserve paired reads during mito refiltering and restore the primary assembly when rescue fails or does not produce a verified circle.
- Replace stale mito outputs on reruns, report current empty/failed states, and handle short circular sequences safely during standardization.
- Honor one-pass `--max-reads` and support cleanup previews; clean only confirmed samples from the current invocation.

## v1.6.8 — Faster population processing and reliable stage reuse

Released 2026-10-18.

- Keep the UCE-to-population path on accepted-contig `pseudoref` by default, with the existing `supported` strategy available for comparison and PanRefV2 optional.
- Validate population stage dependencies and completion receipts before reuse; reject changed references, samples, reads or parameters, and reuse raw joint calls when only genotype/site filters change.
- Budget concurrent mapping and sorting together, limit sort memory, serialize the pipeline for a one-thread budget, and pass the requested thread count to PLINK.
- Stream fixmate through coordinate sorting into duplicate marking, generate BAI while writing final BAMs, and use indexed reference intervals for coverage QC. Keep complete flagstat statistics and single-thread fallback paths.
- Use lossless compression level 1 for final BAMs. On the four-library real UCE subset, this step reduced median runtime from 9.203 to 7.108 seconds while increasing final BAM size by 5.28%; results remained identical.
- Share pipeline lifecycle handling and duplicate-marking arguments; terminate and reap remaining producers when a downstream command fails.
- Fix empty R2 fields, colliding normalized sample IDs, same-file external reference copies (including hard links), executable resolution and failed-consumer cleanup.
- Add reproducible synthetic and real-read UCE integration checks using alignment, variant-calling and population-analysis tools. All 4,000,012 alignment records, variant records, QC and population results match in the final refactoring check; 368 workspace tests passed. See [validation details](docs/development/population-integration-validation.md) for scope and individual benchmarks.

## v1.6.7 — Independent exon backend and read-supported SCO recovery

Released 2026-10-18.

- Added exonerate-rs as an independent exon annotation backend, invoked from the current environment by command name. Miniprot remains available.
- Added reference-coordinate SCO reconstruction with one sequence per SCO: recovered sample bases follow reference order, while missing positions and unresolved conflicts remain N.
- Improved cross-reference evidence projection, short exon candidate screening, and multi-contig conflict handling with read support and auditable rejection reasons.
- Preserved reads containing internal N bases for evidence evaluation and added conservative recovery of observed terminal stop codons.
- Added bounded family scheduling and reduced redundant candidate-chain comparisons while preserving selection and ambiguity handling.
- Fixed output-path overlap checks involving symbolic links and parent-directory components.
- Updated bilingual documentation and generic validation tools; removed sample-specific study materials from the release tree.

## v1.6.6 — Table-based UCE evidence and Apple silicon tuning

Released 2026-10-12.

- Replaced FM-index extension in UCEFilter exact-match evidence with an exact run-k table when run-k ≤ 32 (default 19): each run-k window costs one lookup, and a MEM extends by comparing 32 packed bases per step against each occurrence of its run-k prefix. Occurrence counts, strand masks and seeds, including tie-breaks, are unchanged; larger run-k keeps the FM index.
- Stored the run-k table compactly: two bits per reference base and one fingerprinted `u32` per hash slot, so the faster path uses about 16 MB more peak memory than the FM index on the benchmark below.
- Added host processor and memory detection. `-p auto` reports performance and efficiency cores on Apple silicon, macOS now measures available memory instead of falling back to a 512 MiB UCEFilter fragment bank, and compute threads ask macOS to prefer performance cores.
- Assembler k-mer counting workers now claim small blocks instead of fixed equal slices, so faster cores take more work; counts are identical for any worker count.
- Scheduling is unchanged: stage thread budgets, stage priorities and sample order still follow the GeneMiner2 dispatcher.
- On the 575,435-pair UCE benchmark used for v1.6.5 (Apple M2, `-p 8`, default `filter assemble --assembly-mode uce`), the run fell from 47.3–49.8 s to 32.3–33.2 s: the first-pass filter from 4.8–5.0 s to 1.8–2.0 s and the rescue-round filter from 18.8–20.0 s to 5.5–6.7 s. All result files were byte-identical to v1.6.5 on this benchmark and on real phyluce *Gallus* UCE reads.

## v1.6.5 — Faster UCE recruitment, rescue and assembly

Released 2026-10-11.

- Pruned exact-match (MEM) evidence in UCEFilter: a read start stops extending past run-k once its longest possible match can no longer reach the current best seed, and unique run-k strands are read from a per-row table instead of a sampled suffix-array walk. Seeds, occurrence counts and strand masks are unchanged.
- Rewrote rescue internal-gap QC on packed 15-mer keys with a single pass over reads for both the before and after contigs, and made rescue rollback list `filtered/` and `filtered_pe/` once per round instead of once per restored locus.
- Counted assembler k-mers with 64-bit keys when k ≤ 32 (including the k=21 rescue assembly); larger k keeps the 128-bit path.
- Scheduling is unchanged: stage thread budgets, stage priorities and sample order still follow the GeneMiner2 dispatcher.
- On a 575,435-pair UCE benchmark (2,211 bivalve loci; on-target pairs simulated from real DK40 UCE contigs, off-target pairs from a real WGS library; Apple M2, `-p 8`), the default `filter assemble --assembly-mode uce` run fell from 82.6 s to 49.1–49.6 s: the rescue round from 70.7 s to about 40 s and the first-pass filter from 8.3 s to about 5.3 s. All result files were byte-identical to v1.6.4 on this benchmark and on real phyluce *Gallus* UCE reads.

## v1.6.4 — Exon reference derivation and validated fragment joining

Released 2026-09-21.

- Made external `.faa` files optional in `--assembly-mode exon`. The default route now derives auditable protein references from each coding nucleotide family, treats all six frames equally, rejects internal-stop translations, and resolves ambiguous frames only against a trustworthy within-family anchor; `--gene-protein-reference` remains a per-family override.
- Added `manifest/reference_translation.tsv` and retained derived protein FASTA files under `manifest/derived_proteins/` so every automatic frame and strand decision is reproducible.
- Simplified padded-fragment screening: query overlap is no longer a separate veto, unique coverage follows `--gene-min-model-coverage`, and a one-residue discretization tolerance applies only when deciding whether to attempt reannotation. Final complete-model and intron-containment validation is unchanged.
- Added an integrated GeneMiner2-to-TipSeek innovation schematic and harmonized the bilingual README, workflow guides, command-line manual, output reference, and development notes across exon, UCE, mitochondrial, RAD, population, and repeatome routes.

## v1.6.3 — Integrated exon annotation

- Added `--assembly-mode exon` as the complete protein-guided extension of the default gene-family recovery workflow, with matching per-family `.faa` references and miniprot 0.18 or later.
- Added deterministic exon-model selection and structural QC for coverage, CDS phase, translation, frameshifts, internal stops, splice classes, and competing models, with coordinate-preserving GFF3 and structured audit tables.
- Added conservative two-fragment joining: complementary terminal partial models are N-padded and reannotated, and a join is accepted only when the unique complete model places the entire synthetic interval inside an intron and outside every exon.
- Simplified the public interface so `tipseek` is the default gene workflow, `--assembly-mode exon` adds structural annotation, and `--assembly-mode uce` remains independent.
- Added dedicated Chinese and English exon guides and separated candidate recovery, exon annotation, and phylogenetic resolution into focused documentation.

## v1.6.2 — TipSeek identity and evidence-bounded UCE recovery

- Renamed the public project to TipSeek and changed the main command from `geneminer2` to `tipseek`; documentation and release links now use the TipSeek identity.
- Decoupled UCE recruitment k from exact-match verification k inside UCEFilter, while leaving the existing component defaults unchanged.
- Changed UCE-mode defaults to k=23/step=4 automatic recruitment followed by one evidence-constrained rescue round. Original assembly keeps k=31/step=4 without rescue; explicit `-kf`, `--uce-recruit-mode`, `--uce-rescue-rounds`, and the new `--no-uce-rescue-reads` override the UCE defaults.
- Strengthened `--uce-recruit-mode auto` by expanding gated fragments against the complete panel before ambiguity and unresolved-locus output gates, parallelizing final probe checks, and preserving all pass and rejection evidence in auditable TSV sidecars and archived outputs.
- Made sensitive-pass contigs explicit provisional cores before rescue. The core gate now audits every fallback locus, rejects a core that already contains an exact long inverted repeat, records internal read-chain gaps as review evidence, and lets only anchored cores without review flags seed the existing whole-contig and terminal rescue path. A gap alone remains review-only because same-individual calibration found a correct low-coverage collinear locus with that signal; the candidate is retained without rescue extension.
- Added the TipSeek UCE manuscript and supplementary methods, including the coral benchmark across TipSeek R0/R1/R2, GeneMiner2, and SPAdes + PHYLUCE configurations.

## v1.6.1 — Automatic UCE recruitment and manuscript draft

- Added the opt-in `--uce-recruit-mode auto`, which retries only unresolved UCE loci with a sensitive k=21/step=1 recruitment gate and retains auditable pass and rejection evidence.
- Renamed the public project to TStools while retaining the `geneminer2` entry point and historical compatibility identifiers.
- Added the initial Chinese UCE manuscript draft for collaborative revision and provenance tracking.

## v1.6.0 — Rescue QC and adaptive mitochondrial completion

- Added per-locus UCE rescue guards that revert newly introduced long inverted repeats and unsupported internal gaps.
- Added explicit one- or two-round rescue control and corresponding per-locus status reporting.
- Fixed mitochondrial adaptive checkpoints so deeper read budgets continue until the same validated circular genome is recovered at two consecutive depths.
- Fixed the nightly FASTX fuzz workflow and expanded regression coverage.

## v1.5.9 — UCE scheduling and rescue correctness

- Made the default shared CPU budget `-p auto`: it detects physical cores permitted by affinity or cpuset constraints, then caps that value using cgroup or scheduler limits. Explicit integer values still override auto-detection, while UCEFilter's single supported compute worker remains separate from recruitment's 1--2-unit reservation.
- Hardened UCE raw-read rescue: rescue assembly now uses fixed k=21, preserves only active loci in the rescue reference, and retains evidence from prior rounds. Every terminal extension is independently checked for length, breadth, gap, fragment, and bridge support; failed extensions revert without discarding accepted evidence.
- Added regression coverage for automatic CPU budgeting, fixed-k rescue assembly, active-locus rescue references, terminal-evidence acceptance, cross-round evidence preservation, and per-locus rescue-status reporting.

## v1.5.7 — UCE rescue I/O and PanRefV2.2 graph evidence

- Avoided byte-for-byte sample-directory copies during UCE rescue. Rescue now stages work outside the sample directory and atomically moves the settled round back, preserving rollback and output layout while reducing slow-disk I/O.
- Extended PanRefV2 with quality-masked bounded read ledgers and sequential candidate spools, sparse per-sample unitig evidence, conservative complete sample-backbone paths, stable backbone IDs/coordinates, and explicit bubble QC.
- Resolved acyclic PanRefV2 graphs globally using only observed accepted-read transitions, preserved GFA path orientation, added an adaptive k=25 retry for supported unresolved graphs, and made unitig-edge construction near-linear.

## v1.5.4 — UCEFilter FM-index performance pipeline

- Replaced positional-anchor verification with per-locus FM indexes that report maximal exact matches, retaining repeat-aware orientation handling while substantially reducing UCEFilter index memory.
- Added bounded parallel R1/R2 gzip decode, with zlib-ng used automatically when available; decode overlaps recruitment without changing paired-read ordering or filtering output.
- Compacted evidence and per-locus candidate storage, added memory reporting, and updated the UCE scheduler to budget one compute worker plus two decode workers per sample.
- Validated byte-identical full Octocoral output against the prior storage implementation, alongside Rust and workflow regression suites.

## v1.5.3 — Conservative mitochondrial rescue efficiency

- Kept the existing global adaptive-stop semantics while avoiding a read de Bruijn graph when no terminal mate link reaches the established support threshold; this cannot remove an otherwise admissible component bridge.
- Made mitochondrial rescue seeds reverse-complement-aware and auditable. Contigs containing ambiguous bases contribute their unambiguous ACGT segments; duplicate and non-informative low-complexity seed segments are excluded without using reference similarity as a filter.
- Added `mito_rescue_seeds.tsv` provenance and regression coverage for seed decisions and the read-graph short circuit.

## v1.4 — MainFilter I/O and gzip backend acceleration

- Kept `MainFilterNew` output file handles open for the life of the run instead of reopening on every buffer flush, and raised the process file-descriptor limit at startup to accommodate large per-locus output sets.
- Replaced `String`-based FASTQ/FASTA line reading with byte-level parsing, removing per-line UTF-8 validation and a redundant copy; enlarged the gzip and file input buffers to cut read syscall frequency.
- Added runtime detection of zlib-ng via `dlopen`/`dlsym`: uses its SIMD-accelerated gzip decompression when present in the environment, and falls back transparently to system zlib otherwise with no build-time dependency change.
- Verified byte-identical filtering output across all output modes and both gzip backends on real UCE target-capture data; documented measured gains in `docs/development/mainfilter-performance.md`.
- Added a joint mito rescue round: after the first UCE-style assembly pass, all retained contigs become sample-specific seeds that are combined with the GenBank baits into one rescue reference, then recruited and reassembled together with the original paired reads.
- Replaced the near-identical-consensus adaptive-stop heuristic with an exact, cut- and strand-independent circular sequence comparison; adaptive stages now retain partial assemblies across read-depth increases instead of requiring circularity at every stage, and reuse the immutable GenBank-derived reference cache across stages.
- Added unit tests for the joint rescue reference builder, the exact circular comparator, and the adaptive stage state machine.

## v1.3.2 — Rust consensus generation

- Replaced the production `build_consensus` executable with a Rust implementation while preserving its command name and the existing consensus stage in the main CLI.
- Added SAM and gzip-SAM parsing, CIGAR-aware base/deletion/insertion handling, primary-alignment filtering, multi-reference IUPAC consensus FASTA output, and compatible `.sam.gz` default prefixes.
- Replaced the optional Python matplotlib/SciPy mutation-density plot with a portable Rust bitmap PNG implementation; the consensus production path no longer requires Python plotting dependencies.
- Added Rust unit, gzip/multi-reference/indel/primary-alignment, PNG, and legacy-output compatibility regression tests.

## v1.3 — MainFilter canonical index and safe cache

- Made Rust `MainFilterNew` use canonical k-mers for strand-invariant exact recruitment, retaining the `-gr` flag only as a compatibility alias. Recruitment and per-locus output remain equivalent for identical inputs and parameters.
- Replaced inline/shared multi-locus hit storage with compact packed locus postings, reducing the memory cost of multi-reference dictionaries.
- Added reusable dictionary format v3 with canonical-policy metadata and a SHA-256 fingerprint of reference content. Stale, legacy, or mismatched dictionaries are rebuilt rather than silently reused.
- Added cache-invalidation, randomized lookup, end-to-end, and old-versus-new byte-equivalence coverage for MainFilter outputs.

## v1.2 — Gene QC hardening and documentation refresh

- Added two-pass QC to `gene-resolve`: pre-alignment filtering by translated candidate length and distinct-sample occupancy, followed by post-alignment occupancy and effective-codon-site checks. The new `occupancy_qc.tsv` records both decisions and rejection reasons per family.
- Added `--gene-min-aa-length` and `--gene-min-effective-codon-sites`; occupancy is now explicitly counted by distinct samples, so multiple candidates from one sample cannot inflate a family’s taxon coverage.
- Modernized the Chinese and English README and workflow guides with task-oriented navigation, concise input/output/boundary summaries, dedicated bilingual mitochondrial guides, and a testing-stage support notice.
- Removed two unused legacy Python utilities.

## v1.1 — Gene-family recovery and conservative repeatome analysis

- Added the `gene` workflow for multi-species bait-defined nuclear gene families: candidate recovery, protein-guided miniprot annotation, conservative strict one-to-one clade resolution, and strict or multicopy ASTER2 species-tree inputs with provenance and QC.
- Added the standalone `te` workflow for reference-free short-read repeatome analysis: taxon-balanced discovery, exact-equivalence curation, read-supported conservative annotation, and candidate-read RPM quantification without repeated MainFilter runs.
- Added explicit, reproducible manifests and bounded evidence rules for both workflows; TE annotation never merges repeat equivalence groups and reports weak evidence as unresolved rather than forcing a TE family.
- Added synchronized Chinese and English README, manual, and dedicated Gene/TE workflow documentation; the release build now includes the new Rust executables.

## v1.0 — Reference-level profiling, pan-reference population analysis, and mitochondrial workflow

- Reworked marker profiling into a general reference-level evidence workflow: GeneMiner2 recruitment plus Themisto pseudoalignment now reports per-reference hit counts, fractional shared-query support, and singleton support. Removed the mSWEEP dependency, group-abundance output, and associated CLI options; an optional group map is annotation only.
- Added the experimental `panref` population engine, which builds a graph-backed cohort reference from UCE baits and sample reads while retaining the existing pseudo-reference engine and staged population outputs.
- Added the `mito` workflow for annotated GenBank references: one mitochondrial read pool, UCE-style assembly, overlap merging, mate-link/read-graph validation, and conservative circularity reporting.
- Reorganized Chinese and English READMEs, manuals, profiling/population chapters, and mitochondrial documentation; added ignore rules for generated Cython artifacts.

## v0.9.3 — Deterministic MainFilter I/O optimization

- Avoided retaining FASTQ headers, `+` lines, and duplicate normalized text buffers in default GM2 output and scan-only modes; text-output modes remain byte-compatible.
- On the DK40 target-capture benchmark (one million read pairs), reduced default GM2 filtering time by about 7–9% while preserving all 4,466 GM2 files and the read-count report byte-for-byte.
- Polished the MainFilter performance note with explicit compatibility boundaries, benchmark scope, and release-validation requirements.


## v0.9.2 — Four-chapter documentation

- Reorganized user documentation into Filter, Assembler, Profiling, and Population chapters in both Chinese and English.
- Consolidated UCE workflow and assembler rationale into the Assembler chapter; added the first dedicated generic marker-profiling chapter.
- Reduced duplicated workflow and QC prose in the command-line manuals while retaining command and option references.
- Moved the MainFilter performance note to `docs/development/` and removed superseded workflow documents.

## v0.9.1 — Marker profiling hardening and mode clarification

- Made marker profiling fully group-map driven: dynamic reporting groups, exact reference-to-group coverage checks, content-addressed Themisto cache keys, safer output handling, and expanded QC.
- Made `--profile-kmer-size` apply consistently to both GeneMiner2 recruitment and Themisto pseudoalignment; compute immutable profiling cache inputs once per run rather than once per sample.
- Renamed the public conventional assembly mode from `reference` to `original`. `original` is for exon, SCO, and nuclear or mitochondrial marker recovery; `uce` is for UCE recovery from genome-skimming or target-capture data.
- Updated Chinese and English READMEs, manuals, output descriptions, and assembler documentation for profiling and the `original` / `uce` split.


## v0.8 — Original-Rust default and assembler validation

- Made `original-rust` the `reference + auto` default and renamed the user-facing UCE Rust implementation selector from `rust` to `uce-rust`.

- Documented a fixed-parameter, 40-locus single-thread comparison between the upstream Python assembler and `main_assembler-original-rust`: identical locus status, 38/39 identical best-contig sequences, and a documented remaining difference at `v1__uce-1200`; reference mode now defaults to `original-rust`, while the upstream Python implementation remains available as `original` for strict comparison.

- Restored the byte-identical upstream GeneMiner2 Python assembler for reference-mode fallback and reproducibility.
- Removed the UCE-aware Python fallback source, executable, CLI option, build target, and mode routing; UCE and ITS2 now fail directly when Rust assembly is unavailable or fails.
- Made the upstream original assembler the direct default for reference mode; Rust reference assembly now requires explicit selection.
- Added a Chinese algorithm note comparing the upstream and Rust GeneMiner2 assemblers and separating the contributions of MaSuRCA, SPAdes, and Sparrowhawk from features not adopted.
- Added a versioned binary reference k-mer cache for `main_assembler-original-rust`, with reference identity validation, corrupt-cache rebuilds, and atomic replacement.

## v0.7.2 — Documentation structure and readable Rust internals

- Reorganized the Chinese and English READMEs around mode selection, installation, quick start, and primary outputs.
- Added synchronized UCE and Population workflow guides covering assembly guardrails, rescue fallback, pseudo-reference validation, staged execution, and required QC.
- Added concise Chinese Northeast-dialect comments throughout the Rust MainFilter, Refilter, and Assembler without changing behavior.

## v0.7.1 — Repository cleanup

- Removed the unreferenced population pseudo-reference comparison helper.
- Made `clean` remove Python bytecode caches and made `distclean` remove all generated PyInstaller spec files.

## v0.7 — ITS2 assembly and Rust utility migration

- Added ITS2 multi-candidate assembly with paired-fragment compatibility, equivalence groups, diagnostic support, and EM abundance estimates; ITS2 now remains strictly Rust-only on failure.
- Reimplemented alignment cleanup, sequence merging, reference trimming, and UCE statistics as readable Rust utilities while preserving their command-line contracts.
- Removed the unused MUSCLE integration and obsolete validation-only helper scripts.
- Fixed single-end statistics, rescue scheduling after sample failures, deterministic gene-tree ordering, and top-level CLI error handling.
- Synchronized Chinese and English README, command-line, and output documentation with the current CLI; removed obsolete GUI-era console output and local debug artifacts.

## v0.65 — MainFilter deterministic lookup optimization

- Optimized the Rust primary filter's short-k-mer scan with a DNA lookup table, modulo-free probe scheduling, and `AHashMap` k-mer lookup.
- Kept filtering semantics, command-line options, and cache/output formats unchanged; documented byte-level output verification and the decisions not to add threads, LRU output handles, or low-gain hash alternatives.

## v0.6 — Scalable UCE graph assembly

- Stream filtered reads in bounded batches and count k-mers through parallel, sorted per-batch aggregation.
- Compress non-branching UCE backbone paths into unitigs, retaining bounded decisions only at graph junctions.
- Add optional compact GFA and DOT assembly-graph output via `--assembler-graph-format`.
- Add `--assembler-read-chunk-size` and `--assembler-kmer-count-threads`, while preserving the unmodified Python fallback.

## v0.5 — Rust UCE assembly and reusable population analysis

- Added the high-performance Rust UCE assembler with compact rolling k-mers, a bounded non-backtracking backbone path strategy, reference caching, and parallel per-locus assembly.
- Made Rust assembly the default via `--assembler-implementation auto`; failed or unavailable Rust runs now clean incomplete outputs and retry the unmodified Git-baseline Python assembler.
- Retained strict `uce-rust` and direct `original` assembler modes for reproducibility and diagnosis.
- Added fixed external cohort-reference support, checked resume stages (`mapping`, `calling`, and `selection`), and per-stage variant-count QC to the population workflow.
- Added reusable tools for summarizing UCE validation runs and comparing a population pseudo-reference with an external reference.
- Updated Chinese and English command-line/output documentation and regression coverage.

## v0.4 — Population analysis

- Added the Rust `population` workflow: cohort-reference construction, uniform minibwa mapping, joint bcftools variant calling, and one representative SNP per UCE.
- Added SqCL-inspired longest-eligible-contig reference selection, with a read-support-first alternative and per-sample reference-contribution diagnostics.
- Added all-SNP, one-SNP-per-UCE, and LD-pruned VCF/PLINK panels with PCA for each panel.
- Added automated ADMIXTURE K-range analysis, cross-validation summaries, status reporting, and retained logs.
- Added mapping-rate, coverage-breadth, depth, sample-name, and reference-provenance quality-control reports.
- Added real-tool integration tests for minibwa, samtools, bcftools, PLINK, and ADMIXTURE.
- Updated Chinese and English usage and output documentation.

## v0.3 — Rust primary filter

- Reimplemented the primary read filter in Rust while retaining the original command-line and cache compatibility behavior.

## v0.2 — UCE assembly validation and rescue

- Added UCE assembly guardrails, read-support validation, and controlled raw-read rescue.

## v0.1 — UCE workflow foundations

- Added sequence-integrity fixes and the initial UCE-focused command-line workflow.
