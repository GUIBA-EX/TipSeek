# Exon/intron annotation

[中文](exon_ZH.md) · [gene workflow](gene_EN.md) · [command-line guide](../manual/EN_US/command_line.md) · [Quick start](en/workflows/exon.md) · [SCO](en/workflows/sco.md)

`--assembly-mode exon` extends the default gene-family recovery workflow with protein-guided exon/intron annotation. By default it derives protein references directly from coding nucleotide baits, so separate `.faa` files are not required; external proteins remain an optional override. This mode is not for UCEs.

## Inputs and command

Each `.fa`, `.fas`, or `.fasta` file under `-r` defines one family and may contain coding nucleotide baits from several species, such as CDS or concatenated exons that preserve coding frame.

```text
family_reference/
├── geneA.fasta
└── geneB.fa
```

These nucleotide references are translated automatically with the standard nuclear genetic code. If a bait contains introns, is non-coding, uses a non-standard genetic code, or cannot be interpreted as coding sequence, supply an external protein directory instead. Each override must use the matching family stem and `.faa` extension. The directory may be incomplete: families with `.faa` files use them, while the remaining families still use automatic translation.

`tipseek exon` and `tipseek --assembly-mode exon` run the same complete workflow. Omit stage names such as `filter` and `assemble`. See `tipseek exon --help-all` for advanced options and their original names.

```bash
cli/tipseek exon \
  -f samples.tsv \
  -r family_reference \
  -o exon_output \
  -p 8
```

To override selected families with external proteins:

```bash
cli/tipseek exon \
  -f samples.tsv -r family_reference \
  --proteins family_proteins \
  -o exon_output -p 8
```

The default backend requires miniprot 0.18 or later. Alternatively, select `--backend exonerate-rs` to use `exonerate-rs` from PATH without miniprot. TipSeek first writes recovered candidates to `exon_output/gene/`, then writes structural results to `exon_output/exon/`.

Exon and Gene use the same optimized reference assembler introduced in v1.7.1. Existing commands work unchanged. The optional [assembly timings](gene_EN.md#optional-assembly-timings) exclude the subsequent protein-guided annotation step.

## Optional TSA storage

Add `--annotation-storage tsa` to a full Exon run to compress normalized GFF3, raw alignments and backend logs by sample and family under `exon/annotation_store/`. The default `--annotation-storage files` retains the original directories. Both modes keep the model and coordinate tables, CDS and proteins as ordinary files. Read storage and worker allocation are independent of this setting.

Standard and Sensitive detect either layout without an export. Keep the archives, `exon/manifest/replay.tsv`, Gene results and read evidence together. Do not mix layouts. Missing archives or corrupt records cause an error when read. Use files mode if a single record including its path exceeds 256 MiB.

```bash
cli/tipseek export-annotation --run exon_output -o geneA_gff \
  --sample 1_sample --family geneA --type gff3
cli/tipseek export-annotation --run exon_output -o raw_export --type raw
cli/tipseek export-annotation --run exon_output -o full_export
```

Replace the sample directory name and family ID with your own. Use a new destination outside the input run or standalone annotation directory. Without filters the command restores all normalized GFF3 and raw backend files, including logs. A full export recreates the small files.

## Reuse protein projections

SCO automatically shares reference coordinates across samples in a family when their backbone and ordered protein sequences match. To reuse projections across commands, set an optional cache directory outside the run and output directories. Use a trusted, writable location. Leave the variable unset for no persistent cache.

```bash
export TIPSEEK_PROJECTION_CACHE="$PWD/projection_cache"
TIPSEEK_EXON_PROFILE=1 cli/tipseek exon -f samples.tsv -r family_reference -o exon_output -p 16
TIPSEEK_SCO_PROFILE=1 cli/tipseek sco --run exon_output -o sco_standard -p 16
```

Each file contains only reference-derived data. Changes to the sequence panel, backbone or format version cause a miss. Unreadable or damaged entries are recomputed. Removing this directory between runs only affects performance. Sample-specific bridges, MSA checks and read support are evaluated separately.

With timing enabled, the additional `EXON_PROJECTION_CACHE` or `SCO_PROJECTION_CACHE` line reports memory hits, disk hits, misses and I/O or validation errors. Count only nonempty, nonidentical pairs that need alignment. The hit rate is `(memory + disk) / (memory + disk + misses)`. The count can exceed the number of reported projection rows because secondary profiles also use reference columns.

## Optional annotation and SCO timings

```bash
TIPSEEK_EXON_PROFILE=1 cli/tipseek exon -f samples.tsv -r family_reference -o exon_output -p 16
TIPSEEK_SCO_PROFILE=1 cli/tipseek sco --run exon_output -o sco_standard -p 16
```

Timings are off by default. Set the corresponding variable to `1` to print three tab-separated fields to standard error. Each line contains `EXON_PROFILE` or `SCO_PROFILE`, a stage name and elapsed seconds. The SCO switch covers both Standard and Sensitive.

- `wall.total` measures annotation or recovery, excluding upstream filtering and assembly. Parallel annotation reports input preparation, family processing, output merging (`wall.merge`), temporary file cleanup and replay manifest creation separately.
- SCO reports cache validation, candidate and reference loading, whole-library recruitment in Sensitive, reconstruction and output consolidation. Only executed stages appear.
- `worker.*` sums elapsed time across families for selected operations, including subprocess and file waits. Concurrent work can exceed wall time. Do not add these counters to `wall.*`.

TipSeek moves private GFF3 and raw alignment directories as units and checks individual files when directories overlap. Shared tables retain sample and family order. SCO streams the ordered replay manifest and checks paths, sizes and modification times, including manifests written by v1.7.3.

## Optional miniprot batching

### Linux binary package

Install miniprot 0.18-r281 separately. The Linux package uses `optional/tipseek-miniprot-batch` (V5) by default and includes `optional/tipseek-miniprot-batch-v4` for retries. Keep `cli/` and `optional/` together. Older packages with a compatible V2, V3 or V4 helper still work.

### Source builds

On Linux x86-64 with miniprot 0.18-r281, Python 3.12+, Make, GCC and zlib development files, run these commands from the repository root. Replace the example path with the installed miniprot executable.

```bash
cargo run --locked -p xtask -- build
python3 scripts/miniprot_batch/build.py
python3 scripts/miniprot_batch/check.py --miniprot /path/to/miniprot
export TIPSEEK_MINIPROT_BATCH="$PWD/target/release/tipseek-miniprot-batch"
```

Use `cli/tipseek` in the Exon command above with the same executable supplied via `--gene-miniprot`. The builder downloads and verifies the pinned v0.18 source. Pass `--archive /path/to/v0.18.tar.gz` to build offline. Include the accompanying `LICENSE.miniprot` when distributing the helper.

The source build defaults to Batch V5. Each worker screens candidates before grouping accepted sequences in their original order within one family. V5, V4 and V3 accept up to 128 targets per batch. V2 and explicitly selected V1 helpers accept up to 64. For sparse targets V4 and V5 use an inverted index to identify proteins sharing a seed. It keeps every query seed occurrence and position. Mapping, ranking and GFF3 numbering remain independent for each target. The worker validates the complete response and restores the original candidate order, including rejected records.

V5 reuses sorted protein seeds within a batch and nucleotide seeds only for the same target, strand and interval. It joins equal seed groups before miniprot sorts the anchors. All cached target intervals expire at each target boundary.

To package both helpers, run the commands below. The optional GCC flags `--lto`, `--native` (local CPU only) and `--pgo-training-dir DIR` are independent. PGO requires matching `.fa` target and `.faa` protein files in DIR. The default build uses none of these options.

```bash
python3 scripts/miniprot_batch/build.py --output optional/tipseek-miniprot-batch
python3 scripts/miniprot_batch/build.py --v4 --output optional/tipseek-miniprot-batch-v4
unset TIPSEEK_MINIPROT_BATCH
```

The family queue and `-p` budget are unchanged. Workers read candidate and reference files directly and use assembly flags parsed once per sample. Keep inputs unchanged during annotation. Padded joins and shadow validation retain individual calls. In automatic mode, a missing or incompatible primary helper or a failed V5 batch can use a verified V4 helper in the same package. If no helper succeeds, the worker repeats the whole batch as individual calls. An explicit helper path bypasses the packaged fallback. Command records and stderr can differ.

Set `TIPSEEK_EXON_PROFILE=1` for candidate, accepted target, batch and fallback counts under `EXON_COUNT`. Under `EXON_PROFILE`, `wall.*` measures elapsed seconds and `worker.*` and `helper.*` accumulate seconds across concurrent tasks. Screening includes translation and matching. Batch wait time includes helper execution. These nested times cannot be added together. V4 and V5 report internal helper times. V5 splits `helper.map` into `helper.anchors`, `helper.chaining`, `helper.refinement` (including rechaining) and `helper.dp_extension` (including final ranking). `refine_protein_*` and `refine_interval_*` count hits and misses. `v4_retry_targets` counts retries via V4 and `fallback_targets` counts retries via individual calls.

To select V4 explicitly, run `export TIPSEEK_MINIPROT_BATCH="$PWD/optional/tipseek-miniprot-batch-v4"` from the package root. Use `export TIPSEEK_MINIPROT_BATCH=off` for individual miniprot calls. An explicit path can also select a V1 file-based helper. Invalid explicit paths fall back to individual calls. Run `unset TIPSEEK_MINIPROT_BATCH` to restore automatic discovery.

## Method

1. The default gene workflow recruits, refilters, and assembles reads, then summarizes candidates across samples.
2. Without a matching `.faa`, TipSeek examines all six reading frames equally. A terminal stop is allowed and removed from the protein reference; any frame with an internal stop is excluded rather than repaired or masked.
3. A sequence is accepted directly only when it has one stop-free frame or one frame has uniquely strongest CDS endpoint support from an initial methionine and/or terminal stop. The longest such translation becomes the family anchor. Remaining ambiguous sequences are accepted only when one frame has a unique positive amino-acid 3-mer Dice match to that anchor. With no trustworthy anchor, a tied match, or no positive match, TipSeek emits no protein for that sequence and records `ambiguous_reading_frame`; a matching `.faa` is then required if the family has no other usable reference. Every candidate and decision is recorded in `manifest/reference_translation.tsv`.
4. The selected backend runs independently on each candidate contig. This prevents one partial candidate from suppressing a complementary candidate through target competition.
5. For miniprot, embedded PAF supplies alignment evidence and GFF3 supplies exon/CDS coordinates, strand and phase. The exonerate-rs adapter reconstructs these model fields from vulgar operations and observed candidate DNA; both backends use shared structural QC.
6. Overlapping models compete deterministically by structural defects, protein coverage, alignment score, identity, splice evidence, and backend model rank. Non-overlapping models remain independent.
7. Selected models are classified, written to structured audit tables, and routed to resolve-eligible or unresolved output.

`N` and other IUPAC bases are preserved in genomic outputs, so reported coordinates always refer to the candidate sequence used for annotation.

## Model acceptance

Only selected `complete`, `terminal_partial`, and `internal_partial` models can enter `cds/` and later `gene-resolve`. An eligible model must have:

- no frameshift or internal stop;
- explicit, continuous CDS phase;
- CDS length divisible by three;
- translation without `X`;
- no unrecognized noncanonical splice;
- no unresolved model competition.

A single terminal stop codon is retained in the annotated CDS. It and the corresponding terminal `*` are removed together only when protein and codon alignments are prepared. Other states—including `low_coverage`, `frameshifted`, `internal_stop`, `phase_inconsistent`, `ambiguous_cds`, and `ambiguous_model`—remain under `unresolved/` and in the manifests.

## Short exons and multi-contig recovery

Exon mode searches remaining reference seeds and recovers unbranched paths from supported, nucleotide-unanchored read-graph components, retaining candidates of at least 30 nt; ordinary gene mode retains its existing behavior. Miniprot uses `-L 10 -n 2 --outc 0` to retain short evidence. Low-coverage fragments are not thereby accepted for resolve.

Reference-ordered chains can include two or more contigs and internal fragments covering at least 10 aa with ≥80% identity and no structural defects or query gaps. The same contig cannot re-enter a chain. Adjacent identities must differ by no more than 15 percentage points. Overlapping CDS must agree base-for-base at the reference coordinates; there is no fixed overlap-length cap. Indel-bearing overlaps without a reliable coding-coordinate correspondence are not trimmed. Near-equal alternative chains are ambiguous. Search is bounded to 128 nodes per protein and 64 paths per endpoint; truncated searches remain unresolved. Equivalent contig orders inferred through different reference orthologs are deduplicated.

`fragment_cds/` contains explicitly unvalidated reference-guided CDS hypotheses, excluded from automatic resolve. Missing internal coding residues are represented by three Ns per amino acid; these are not intron padding. Only coordinate-compatible CDS fragments are exported.

For a unique chain meeting coverage and terminal requirements, the selected backend reannotates oriented source contigs separated by `--gene-fragment-padding` Ns (default 100). Acceptance requires one complete forward model, every padding interval wholly inside an intron and outside exons, and coding support from every source fragment. An alignment that skips the middle source is rejected. Accepted CDS has no synthetic coding bases; genomic padding remains in supercontigs/intron outputs. Missing splice flanks or unresolved copies can still prevent a join.

`manifest/fragment_chains.tsv` records all source members, reference coverage, coding gaps and trimming. `fragment_groups.tsv` retains first/last endpoints. `physical_linkage=unverified` applies even after structural reannotation: inferred order does not prove physical linkage, copy identity or the real intron length. Padding set to zero disables stitching output while retaining diagnostics.

Coverage now subtracts query-only gaps (`I` in miniprot; query-only `G` in Exonerate). Models spanning both reference termini but missing internal reference residues are `internal_partial`, not complete, and cannot pass complete padded-join validation. This is a reference-relative distinction, not proof of a biological exon deletion.

### Local coding fragments

Exon mode automatically scans screened sample candidates in six reading frames, including candidates for which the backend returned no model. Each frame is translated once. A compact filter skips absent five-residue words. Every possible match is checked against the full key. Each end requires an exact five-residue anchor unique in the selected family protein. Ungapped ten-residue windows must match exactly. Sixteen-residue windows allow one internal substitution. Both peptides must contain at least five distinct standard amino acids.

Overlapping windows on one diagonal merge. Incompatible placements of overlapping source DNA are discarded. An `independent` block lies wholly outside previously observed coding positions. A partly overlapping hit can supply missing codons only when every observed base in the overlap agrees and the new codons translate exactly to the chosen reference residues. The output retains the sample DNA. The added interval cannot reuse an eligible model’s source exon or overlap independent fragments.

A single candidate spanning a gap of 1–9 codons with at least five consecutive matching codons on each side is recorded as `internal_gap`. Other additions require at least five missing codons and five matching codons on at least one side (`partial_overlap`). These anchors must come from prior model evidence. Fragment TSV columns `method`, `left_anchor_aa` and `right_anchor_aa` identify the rule and flanking lengths in coding order. Disagreement masks the affected base with N regardless of copy counts. Single-exon models that exactly match repeated positions in their reference protein receive the flag `ambiguous_peptide_position` and are excluded from SCO placement. This check cannot distinguish every paralogue.

Two additional checks use the same frozen mask after local recovery. Only wholly missing codons can be added. New fragments cannot seed another extension. Conflicting bases remain N. The fragment TSV includes a `support_id` column, left empty for the initial independent and overlap passes.

- `joint_overlap` extends a placed fragment with a different candidate. Seven contiguous codons must encode a unique peptide with at least five distinct residues. An exact 21 nt overlap must occur only once across both strands of the extending candidate. At least three consecutive new codons must match the backbone translation. Existing exon and local fragment intervals cannot supply the new sequence. The supporting candidate ID identifies the overlap donor. This evidence does not establish linkage or phase.
- `projection_bridge` recovers 1–9 residues lost to local identity filtering. All optimal alignments must agree on consecutive coordinates. Three retained identical residues on each side must be supported by one contiguous sample exon. Each added codon must encode the residue of either the source or the backbone protein. The supporting ID identifies the source protein. Ambiguous placements, indels and weak global homology remain excluded.

- `exon_fragments/<family>.fasta` and the matching TSV give observed fragments and their origins. Source nucleotide and target protein coordinates are zero-based and half-open. Reverse hits are oriented in coding order. These fragments do not establish splice boundaries and do not enter complete CDS or automatic resolve.
- `sco/<family>.fasta` includes the additional coding evidence. A missing amino acid occupies three Ns. Only the separate fragment scaffold uses a fixed separator for uncertain connections.
- An external family `.faa` containing hyphens in the directory supplied with `--gene-protein-reference` is treated as an existing protein alignment. Use unique IDs and equal-width rows containing at least one amino acid each. Annotation uses ungapped proteins. The optional `sco_aligned/` output retains three nucleotides per supplied column. Each model follows its reference row, and supplementary fragments follow the selected backbone row. Only supplied alignments generate this extra FASTA.

#### Multi-reference recovery and candidate divergence

After the preceding passes, TipSeek builds a star alignment on the selected backbone. It retains only coordinates shared by all optimal pairwise alignments. A supplied MSA adds a column-agreement check. Insertions never lengthen the primary sequence. IDs that differ only by a terminal `__auto1` to `__auto6` suffix count once. Other IDs count separately. Supply one representative protein per species to interpret counts as species support. TipSeek does not infer taxonomy.

- `msa_star` and `msa_supplied` recover codons omitted by the local identity filter. A contiguous five-residue sample peptide must have at least four distinct residues and support from three reference groups in the same columns. Two observed codons immediately outside each end of a missing run of up to nine codons must match the candidate DNA exactly. Each accepted codon has a separate record with its source protein ID.
- `short_exon` rescans all six frames for exact 6–9 residue matches. The first five residues must be unique in the backbone and each five-residue window needs support from at least two groups. Matches of 6–7 residues need both flanking AG and GT in coding order. Matches of 8–9 need at least one. The support field records the observed boundaries. These fragments alone cannot establish splicing.
- `sco_qc/<family>.tsv` reports reference groups, comparable pairs and flagged pairs per sample. Unique exact containment collapses redundant candidates. Within-candidate codon conflicts are excluded. A `possible_paralog` pair shares at least 10 called codons, differs at four or more bases and has at least three amino acid differences affecting at least 10% of shared codons. The report lists the union of differing residue positions and up to eight representative patterns, prioritizing longer overlaps. Coordinates are zero-based and half-open. Shared codons can be discontinuous. `no_comparable_pair` indicates insufficient overlap and `no_flag` indicates no threshold crossing. This screen leaves sequences unchanged. Alleles and alignment errors can also produce a flag.


See the [validation record](development/exon-fragment-validation.md) for installed-binary tests.

### Long introns and disconnected fragments

If Exon annotation yields neither a selected complete model nor a validated padded join, TipSeek can write a unique chain of non-overlapping hits in protein reference order to `fragment_scaffolds/<family>.fasta`. Hits can lie on separate contigs or on the same strand of one contig in collinear order, separated by more than `--gene-max-intron`. Each fragment retains its observed genomic span in transcription order. The default separator is 100 Ns. Set `--gene-fragment-padding` to change its length or to 0 to disable joining.

The Ns mark an unknown interval that may include intronic or missing coding sequence. They give no estimate of intron length, splice boundaries or copy identity. These records carry the label `reference_ordered_unvalidated` and stay separate from CDS, SCO and automatic resolve. Both sides require eligible hits. Competing paths, truncated searches and conflicting read evidence prevent the corresponding joins. Reads spanning the entire intron are optional.

`manifest/fragment_scaffolds.tsv` lists the source contig, strand, protein interval, source and output coordinates and preceding padding for each part. Intervals are zero-based and half-open.

## Paired-read audit and unanchored rescue

Only new unanchored components (`assembler_seed_position=-2`) undergo a six-frame protein screen: one ungapped 10-aa window with at least eight matches and at least four distinct residues in each window. Rejected candidates remain in the input and receive `protein_screen_rejected`; anchored candidates bypass this screen. This conservatively excludes isolated low-complexity or shorter continuous coding evidence, not proof that it is noncoding.

Annotation uses all first-pass pairs in each sample’s `filtered_pe/` directory. The default is GM2. For paired FASTQ input, select [compact TSR storage](filter_EN.md) when starting the Exon workflow.

```bash
tipseek --assembly-mode exon --read-storage tsr -f samples.tsv -r refs -o exon_output -p 4
```

For separate annotation, point `--gene-reads-root` at the original workflow directory (`gene_workflow annotate --reads-root`). Each sample uses `reads.tsr` if present. Otherwise TipSeek reads paired GM2 or FASTQ files, including gzip-compressed FASTQ. FASTQ names and counts must match. GM2 relies on the original mate order. Families without reads are marked `reads_unavailable`. Missing mates, inconsistent pairs or mixed TSR and legacy files cause errors.

A family-wide index audits original contigs once. Only unique, full-length ungapped placements of reads ≥90 nt with ≤4 substitutions and a ≥2-substitution advantage over the runner-up count. Repetitive or overflowing searches remain unassigned. Coordinate-identical pairs are deduplicated. Both ends must be entirely exonic and inward after orienting the source fragments. Two distinct low-mismatch pairs give `paired_read_support`, which is not proof of physical linkage. No bridge is merely insufficient evidence, particularly across long introns.

Following HybPiper's asymmetric mismatch principle, at least five distinct pairs with one exact mate and another having 3–4 substitutions, exceeding low-mismatch support, trigger `discordant_read_warning`. Such chains are withheld from CDS hypotheses and automatic padding. This limited audit does not model base quality, indels or insert length; it is not a general-purpose read mapper or a false-merge-rate estimator. Orientation conflicts are reported separately.

Both backends use a GeneMiner2-style SCO task queue. `-p` controls concurrent SCO workers (at most 64); a worker handles one entire SCO and immediately claims another on completion. Individual alignment processes remain single-threaded. As the SCO queue drains, remaining families can borrow idle slots for candidate jobs within the shared CPU budget; the two concurrency limits are not multiplied. Workers own isolated directories; outputs merge in stable sample, family and candidate order. `manifest/execution.tsv` records the scheduling mode, and the log reports completed SCO tasks.

See `read_audit.tsv`, `fragment_read_support.tsv`, and `completion_audit.tsv` under `manifest/`. Internal join flanks are limited to 120 observed bases around each model, retaining outer termini; `join_sources.tsv` records the retained original coordinates. Full structural reannotation remains mandatory.

## Main options

| Option | Default | Meaning |
| --- | ---: | --- |
| `--gene-protein-reference` | auto-derived | Optional `.faa` directory; matching families override automatic translation |
| `--gene-exon-backend` | `miniprot` | Independent backend: `miniprot` or `exonerate-rs` from PATH |
| `--gene-sco-reference` | automatic | Reference record ID for the SCO coordinate backbone; matching must be unique |
| `--gene-miniprot` | `miniprot` | miniprot executable |
| `--gene-max-intron` | `50000` | Maximum intron length passed to the selected backend |
| `--gene-min-model-coverage` | `0.20` | Minimum protein coverage for a normal partial model; padding trials alone allow a 1-aa discretization margin |
| `--gene-complete-coverage` | `0.80` | Minimum coverage for a complete model; both protein ends are also required |
| `--gene-fragment-padding` | `100` | Ns between fragments for validation and scaffold output; `0` disables joining |
| `--gene-reads-root` | workflow output | Workflow root containing per-sample recruited paired reads |
| `--gene-flank` | `0` | Observed bases added on each side in `genes_flanked/`; never N-padded |

## Outputs

```text
exon_output/
├── gene/                         # recovered candidates and family summaries
└── exon/
    ├── sco/                      # one reference-ordered sequence per sample per SCO; missing/conflicting bases are N
    ├── cds/                      # resolve-eligible CDS; no padded N in exons
    ├── proteins/                 # one-to-one with cds/
    ├── exons/                    # one record per supported CDS exon
    ├── introns/                  # one record per predicted intron
    ├── genes/                    # observed single-contig gene spans
    ├── genes_flanked/
    ├── supercontigs/             # selected spans; validated joins may contain intronic N
    ├── gff3/                     # normalized gene/mRNA/exon/CDS/intron hierarchy
    ├── raw_miniprot/             # miniprot backend only
    ├── raw_exonerate/            # exonerate-rs backend only
    ├── models/
    │   ├── gene_models.tsv
    │   └── gene_segments.tsv
    ├── manifest/
    │   ├── reference_translation.tsv # automatic frame/strand selection audit
    │   ├── derived_proteins/     # automatically derived proteins actually used
    │   └── ...                   # candidate, ID, warning, fragment, and command audits
    └── unresolved/
```

Use `manifest/reference_translation.tsv` for reference source and frame selection, `models/gene_models.tsv` for model-level status and eligibility, `models/gene_segments.tsv` for coordinates and splice classes, and `manifest/fragment_groups.tsv` for every attempted padded join. Continue with:

```bash
cli/tipseek gene-resolve --gene-input exon_output/exon -o gene_resolved -p 8
```

See the [gene workflow guide](gene_EN.md) for resolve QC and strict or multicopy species-tree inference.

## Optional Exonerate comparison (stages 1–2)

Pass `--gene-exonerate-shadow` in exon mode to compare each candidate and each attempted N-padded sequence using `exonerate-rs` from the current environment’s PATH; no executable path is required. The option is off by default; Exonerate is not bundled. Miniprot and the existing QC remain the sole source of accepted models, CDS, and padding decisions.

The comparison runs `protein2genome --exhaustive no --subopt no --score 1 --revcomp yes`, using `--gene-max-intron` and a 60-second timeout per alignment. Failed, timed-out or invalid runs are audited as failures, not no-hits. Workflow I/O errors still propagate.

`manifest/exonerate_shadow.tsv` records raw miniprot model counts, Exonerate hit counts, matching counts, scores, protein/genomic intervals, CDS intervals and frameshift operation counts. Intervals are zero-based, half-open and genomically ascending, including reverse-strand hits. `stage` distinguishes `candidate` and `padded_join`. `raw_exonerate_shadow/` retains version output, arguments, input snapshots, stdout/stderr, status and elapsed time after temporary workflow files are removed.

`reported_hits_match` means every reported Exonerate hit has a miniprot raw model with the same protein interval, strand, genomic span and CDS intervals. It does not establish equivalent candidate sets, CDS phases, identity, structural QC or accepted models: this Exonerate mode reports only best paths, while miniprot can report multiple models. Frameshift operation counts are not assumed to have miniprot's semantics. Coordinate differences need investigation and do not identify a winner. The stage-2 adapter also writes `normalized_models.tsv` in each comparison directory, applying the shared structural QC to reconstructed CDS phases and translated proteins. Identity explicitly counts matching aligned M/S amino-acid pairs, excluding gaps; substitution-matrix positives are unavailable (`.`). These diagnostic models do not enter selection. For independent annotation rather than diagnostic comparison, use `--backend exonerate-rs` as described below.

Complete status now requires both reference-protein ends to be covered. Even a small terminal omission produces `terminal_partial` and `query_start_truncated` or `query_end_truncated`. A reconstructed non-M start aligned to the origin of an M-starting reference is marked `reference_start_mismatch`; such partial models cannot validate a complete padded join. Complete is a structural/reference-coverage category, not proof of biological correctness, and miniprot is not treated as ground truth.

## Independent Exonerate backend

Add `--backend exonerate-rs` to an exon command to use Exonerate for candidate annotation, model selection and padded-join reannotation. The executable is resolved as `exonerate-rs` through the current PATH, without an executable-path argument or a miniprot dependency. Miniprot remains the default. This option cannot be combined with `--gene-exonerate-shadow`.

```bash
cli/tipseek exon -f reads.tsv -r references -o exon_output -p 8 \
  --backend exonerate-rs
```

For existing candidates, the component accepts `gene_workflow annotate --backend exonerate-rs --input gene_output/gene --nucleotide-reference references --out exon_output/exon`.

Both backends use shared structural QC and padding gates. `raw_exonerate/` preserves vulgar output, input snapshots, arguments, exit status and stderr; `manifest/backend.tsv` records engine/version and identity semantics. Standard model, CDS, protein, GFF3 and resolve input layouts are preserved. Exonerate identity counts aligned M/S amino-acid pairs; unavailable substitution-matrix positives are exported as `.` rather than fabricated PAF evidence.

The current mode uses `protein2genome --exhaustive no --subopt no --revcomp yes`, a 60-second per-alignment timeout and bounded SCO-level parallelism (`-p`, at most 64 concurrent SCO tasks); each Exonerate process remains independent. An unavailable executable fails before old output is removed. Failed candidates are marked `exonerate_failed`, distinct from no-hits; malformed output fails the task. Best-path search does not guarantee recovery of repeated loci, and candidate sets, scores and terminal handling are not interchangeable with miniprot. Timing and accepted-model counts are not accuracy measures.

Per-model padded reannotation diagnostics are retained in `manifest/padded_models.tsv`, including reference intervals, model state, QC flags and failed join checks. These distinguish missing terminal residues, splice defects and failures to bridge the N padding. Backend CDS outputs may differ by a retained terminal stop codon (3 nt); a file mismatch alone does not establish a splice difference.


## One recovered sequence per SCO

`exon/sco/<SCO>.fasta` contains one sequence per sample in a fixed reference coding coordinate system. Missing bases and unresolved disagreements are N; reference bases are never copied into gaps. Structurally clean short exon evidence survives whole-gene competition. This is an unphased evidence composite, not a validated single-copy CDS or physical cross-contig linkage.

Use `--gene-sco-reference reference_id` (component: `--sco-reference reference_id`) to choose a reference record within each SCO. Matching must be unique. Without it, the backbone is selected across the entire cohort by identity-weighted unique residue support, with a penalty for atypical reference lengths. Duplicate or contained hits cannot inflate this score. Evidence against other references is projected only through unambiguous, locally anchored protein coordinates; insertions and repeat-shift alternatives remain unmapped. An original sample codon assigned to multiple backbone positions masks those positions as N. Both backends retain residue-to-CDS maps, including query gaps, target insertions and split codons. Inserted sample codons are omitted from the fixed-coordinate composite but retained in original models. A terminal-stop coordinate present in the translated nucleotide reference is filled only from an observed sample stop, otherwise NNN. Automatically reverse-translated or shifted references use the selected coding translation's coordinates; consult `reference_translation.tsv`.

`manifest/sco_recovery.tsv` reports observed, missing and conflicting bases and unmappable models. `exon_candidates.tsv` and `exon_candidate_sources.tsv` preserve coordinates, source models, boundary evidence and read coverage without separate candidate-exon FASTA exports. Individual uniquely mapped mates support exon sequence even when their partner is unmapped; they do not establish linkage. Legacy model/GFF/exon outputs remain diagnostic; use `sco/` for the requested per-SCO result.


<a id="sco"></a>

## Recover SCOs from an Exon run

**Standard** is the default for `tipseek sco`. It reuses cached alignments and paired reads assigned to each family. **Sensitive** also checks other reference proteins and scans the full paired library to recover more missing sequence. Both reuse the original annotation.

```bash
cli/tipseek sco --run exon_output -o sco_standard -p auto
cli/tipseek sco --run exon_output -o sco_sensitive --sensitive \
  --panel family_reference --library libraries.tsv -p auto
```

Keep `exon_output/gene/`, `exon_output/exon/` and each sample’s `filtered_pe/` until replay finishes. Use a new output directory outside the original run. Results go to `sco/<family>.fasta`. Missing bases and unresolved conflicts remain N.

Sensitive requires a tab-separated table with a header and one row per sample. Match the directory names in `exon_output/gene/samples/` exactly. Use absolute FASTQ paths or paths relative to the table. Replace `1_Sample` and the example paths with your own.

```bash
printf 'sample\tread1\tread2\n1_Sample\treads/R1.fq.gz\treads/R2.fq.gz\n' > libraries.tsv
```

The panel is optional for Standard and required for Sensitive. Supply one nucleotide FASTA per family to include targets without candidates. Use the same panel and backbone when comparing modes. Sensitive can introduce additional disagreements. Greater coverage alone cannot establish orthology.

For separate caches, use `--annotation DIR` and `--input DIR` to override `<run>/exon` and `<run>/gene`. Keep `--run` pointed at the family read root. Use `--backbone exon_output/exon/manifest/sco_recovery.tsv` to fix reference selection. Supply synchronized paired FASTQs, optionally gzipped, and allow temporary disk space for shortlisted reads.

### Existing scripts

The component `gene_workflow recover-sco` keeps legacy aliases and its existing behavior when no mode is specified. The following cache-only replay omits the family read rescue enabled by default in `tipseek sco`.

```bash
cli/bin/gene_workflow recover-sco --annotation output/exon --input output/gene \
  --out recovered_sco --threads 16
```

Add `--sco-backbone-manifest output/exon/manifest/sco_recovery.tsv` to preserve each original backbone for a coordinate-matched control. Recovery reads the original candidate DNA, saved alignments and cached reference proteins, and fails on missing required caches. It does not recruit reads, assemble contigs or rerun alignments. `manifest/reference_projection.tsv` audits coordinate mappings; `sco_selection_control.tsv` reports the reference-selection-only control. Use the candidate DNA associated with the original annotation.

Redundant evidence across contigs is compared only when an entire observed contig (at least 30 nt) occurs exactly once in another observed contig at least 30 nt longer, including reverse-complement containment. Inferior models are removed only when the existing identity, informative extra context and complete physical-codon containment requirements also hold. Base variants, repeat placements and near ties remain unresolved. This does not establish same-copy linkage.

Read support allows N in reads but counts every N as a mismatch, never a deletion or wildcard. Full-length placement, uniqueness and the runner-up edit margin remain required. Exact containment of a short contig inside a read supports only its local sequence, not a paired link.

Add `--reads-root output` to cache replay to recompute paired-read chain evidence in `chain_audit/<sample>/<SCO>.tsv`, including ambiguity, search limits and supported edges. This diagnostic does not insert chain hypotheses or unknown bases into the SCO composite. Normal annotation plans chains before global model competition; repeated planning on previously selected models recomputes competition within each reference.

When protein alignment omits the stop, SCO recovery can inspect the immediately adjacent in-frame triplet on the same original contig. This requires an exact, unique ten-residue terminal anchor containing at least five distinct amino acids, consecutive projected coordinates and no terminal coding gap. Only observed stop codons are used, only if the nucleotide reference contains that coordinate; disagreements remain N. There is no downstream search, cross-contig stop inference or reference-base filling.

An observed 30–59 nt candidate failing the ordinary protein screen can receive a supplemental exact eight-residue screen when at least two coordinate-deduplicated, uniquely placed reads jointly cover its entire contig. The anchor must contain at least five distinct amino acids; repeat placements and conflicting strand/frame evidence fail. Passing only permits backend alignment: existing model and projection checks still apply. This rescue is disabled without reads, does not infer unobserved microexons, and never treats short-contig coverage as paired linkage.

Chain filtering stops comparing later paths once overflow of the retained prefix is certain. Candidates are sorted and survivors are append-only, so the first 64 paths, search-limit flag and ambiguity decisions are unchanged. This optimization does not relax conflict or splice checks.

From v1.6.11, give manual `recover-sco` runs a fresh, separate output directory. Sample subsets are allowed. Empty inputs or unmatched families fail. New annotations record paths, sizes and modification times for candidate DNA, protein references and raw alignments in `manifest/replay.tsv`. Changes that preserve both size and modification time can go undetected. Repeat annotation after changes. Legacy caches without an inventory trigger a warning.

### Read recovery shared by both modes

Standard and Sensitive automatically detect `<run>/<sample>/filtered_pe/reads.tsr` or paired `<family>_{1,2}` files (.gm2, .fq, .fastq, .fq.gz or .fastq.gz) in that directory. Both modes read all first-pass assignments without the assembly bitmap `reads.keep` or a FASTQ export. Sensitive also requires the original paired library via `--library`. Omit `--cleanup-intermediates` during Exon runs intended for SCO recovery. Missing sample directories, missing mates and mismatched pairs cause errors. Families without supporting reads retain existing calls or all Ns.

The strict and adaptive passes share six-frame translations and five-residue seed lookups. They evaluate competing hits and count support independently. Sensitive can reuse the same reads and translations after copy resolution. If the replay data exceed 2 MiB for a sample and family, it rereads that entire family from the original source. Both paths use the updated mask. Keep the read files unchanged until the command finishes.

1. Search both mates in six frames for exact peptides overlapping missing codons. Require unique five-residue end anchors, at least five distinct amino acids and agreement with existing bases. Exclude competing frame placements. Six or seven residues require flanking AG and GT, eight or nine require at least one boundary.
2. Place 18 nt words at fixed coding coordinates. Count at most one vote per pair and projected start. Short-only words require two starts, others three. Adjacent words must overlap by 15 identical bases to form a local assembly. Conflicting branches break paths. Keep previously called and conflict-masked sites unchanged. The reference defines coordinates but contributes no nucleotide sequence.
3. `read_rescue/<family>.tsv` reports paired input and recruited counts, branch counts and reconstructed blocks. Pair counts repeat on each block, so count them once per sample and family. Coordinates are zero-based and half-open. Blocks can include known anchors or masked Ns. Use `added_nt` for the net increase. The minimum start count is capped at 32. Short-only paths are labelled `short_consensus`. These observations do not establish splice junctions, linkage or a complete transcript.
4. `candidate_scores/<family>.tsv` describes candidates with at least ten unambiguous codons after collapsing exact containment. The score is `100 × M / (C + 10) × (1 − D / C)`, with C called codons, M matches to the backbone protein and D codons overlapping the family’s flagged divergence positions. It ranks pre-rescue evidence for review. It is not a calibrated probability and never selects an orthologue or overwrites conflicting calls.

### Copy grouping and low-coverage recovery

**Candidate paths.** Before pooling, collect unambiguous codons at unique coordinates. Process candidates with at least ten codons in descending length order. Merge only into a unique compatible group sharing at least ten codons with no conflicting bases. Groups describe local compatibility. Their number does not estimate gene copy number. Competing groups must share at least ten codons with at least four nucleotide differences and three amino acid differences spanning at least 10% of shared codons.

Forward and reverse dynamic programming compares the best paths through each alternative codon. A protein match scores one point and switching groups costs four. Weakly supported disputes and disjoint active groups break the path. Require a margin of three and a local protein match. Compare observed 18 nt words at a common six-codon footprint. Require three distinct pair starts for the proposed group. Veto competing codon support at the site or competition involving that proposed group within five codons. Require an exact copy of the supported 18 nt footprint in the final sequence. Recheck overlapping footprints after any withdrawal. Commit only after read rescue and only at masked nucleotide conflicts. Coordinate conflicts and previously called bases remain unchanged.

**Adaptive recruitment.** Both passes use the original mask. The second pass adds calls only where strict rescue still has missing data. Exact matches with three consecutive known sample codons may use two distinct pair starts. A tolerant match spans at least 14 residues with one internal substitution, five or more exact residues on either side and unique terminal five-residue anchors. Such windows require three starts with sample anchors and four without. Counts use distinct templates and start offsets without Phred weighting. Retain N without evidence.

**Outputs.** In `sco_copy_qc/<family>.tsv`, `aa_0` is the zero-based codon coordinate. A dot denotes no comparable competition or no selection. `groups_and_codons` lists group IDs, candidate IDs and codons. Compare `proposed_group` with `selected_group` to review abstentions. The margin is a score difference, not a probability. Start counts are capped at 32 and are also zero without a comparable footprint. `nearby_rival` marks local competition. `context_veto` marks a withdrawn call whose footprint did not survive in the composite. In `read_rescue`, paths containing tolerant windows are labelled `tolerant_path`, other supplemental paths `adaptive_path`. Sum `added_nt` because context can overlap. Closely related copies and alleles can remain indistinguishable. If only a competing copy is sampled and the backbone favors it, a supported call can still be wrong.

### Optional Sensitive library cache

When repeating Sensitive with the same libraries and panel, choose a trusted, writable cache directory outside the run and output directories. Persistent caching is off by default. Standard does not use this cache.

```bash
export TIPSEEK_LIBRARY_CACHE="$PWD/library_cache"
TIPSEEK_SCO_PROFILE=1 cli/tipseek sco --run exon_output --mode sensitive \
  --panel family_reference --library libraries.tsv -p 16 -o sco_sensitive_new
```

The first run stores compressed, ordered sequence pairs by family in one file per sample. Use a new output directory for each run. Keep the original libraries. The cache omits FASTQ names, qualities and final SCOs. Protect the cached sample sequences as you would the original data.

The cache checks the format version, sample, family list and the canonical paths, sizes and modification times of panel files and ordered mates. Unix checks also include device, inode and change time. A missing or corrupt entry triggers a fresh scan. The compressed stream has a checksum. To avoid rereading whole libraries, input identification relies on filesystem metadata. Choose a new cache directory if your storage can preserve that metadata across content changes. Run `unset TIPSEEK_LIBRARY_CACHE` to disable reuse.

`SCO_LIBRARY_CACHE` counts sample hits, misses and disabled lookups. The hit rate is `hits / (hits + misses)` when the denominator is positive. Timings include indexing, scanning and cache I/O in `wall.library` and subsequent reconstruction in `wall.rebuild`. Projection cache statistics are separate.

### Additional Sensitive steps

- **Multi-reference checks** groups translated reference IDs, excludes the backbone source and collapses identical projected rows. At least two sources and two thirds of the available votes must agree on an amino acid. Other columns abstain in copy selection and fall back to the backbone for recruitment. A source ID need not represent a distinct species. The protein guide never supplies nucleotides.
- **Library rescue** scans each uncached library once per replay using a deterministic subset of canonical 19-mers. Shared seeds do not vote. Pairs with evidence for multiple families are discarded. Within a family, exact ordered sequence pairs already in the pool or already accepted are skipped. A library window needs at least one additional start. These reads do not choose between copies.
- Both extra passes use the same pre-extension mask and require at least three distinct starts per retained window. They skip masked conflicts. The library pass cannot overwrite the reference pass. Inspect `sco_copy_qc/` for votes, `sco_extensions/` for provenance and `manifest/library_scan.tsv` for library totals. Count the repeated family totals once and sum only `added_nt` across fragments. Review [validation](development/exon-fragment-validation.md) before interpreting new calls.
