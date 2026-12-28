# TipSeek Command-Line Guide

[中文](../ZH_CN/command_line.md) · [project overview](../../README.md) · [output guide](output.md) · [Workflow guides](../../docs/en/index.md)

TipSeek is a Rust-native command-line toolkit for reference-guided gene and UCE recovery, exon/intron annotation, animal mitochondrial assembly, RAD augmentation, marker profiling, population analysis, and conservative repeatome analysis. Try the [three runnable examples](../../examples/README.md) with synthetic reads and expected outputs. The [integrated schematic](../../docs/assets/tipseek-vs-geneminer2-innovations.png) summarizes the additions beyond the GeneMiner2-derived gene-recovery core.

## 1. Building from source

### 1.1 Build dependencies

A complete build requires:

- a C/C++ compiler and [zlib](https://zlib.net/);
- [Rust and Cargo](https://www.rust-lang.org/tools/install/);

Rust/Cargo is required for the complete current build, including the primary read filter, secondary filter, assembler, population workflow, alignment cleanup, sequence merging, reference trimming, and UCE statistics.

On Ubuntu, first install the system dependencies:

```bash
sudo apt install build-essential zlib1g zlib1g-dev
```

### 1.2 Runtime dependencies

The phylogenetic workflow calls a subset of the following external programs, depending on the selected stages:

```bash
conda install -c bioconda \
  aster blast clustalo fasttree iqtree mafft magicblast miniprot minimap2 raxml-ng trimal veryfasttree
```

Optional and population-specific tools:

- `--alignment-filter alifilter` requires a separate AliFilter installation with `AliFilter` in `PATH`.
- `population` requires `minibwa`, samtools, bcftools, and PLINK 1.9.
- ADMIXTURE performs ancestry analysis. If it is absent, population analysis still completes cohort-reference construction, VCF generation, PLINK export, and PCA, while recording its status as `unavailable`.

Population executables are located through `PATH` by default. Override them individually with `--population-minibwa`, `--population-samtools`, `--population-bcftools`, `--population-plink`, and `--population-admixture`.

### 1.3 Download and build

```bash
git clone --depth 1 https://github.com/GUIBA-EX/TipSeek.git
cd TipSeek
cargo run --locked -p xtask -- build
```

The generated entry point is:

```bash
cli/tipseek -h
```

Run the same Cargo command again after updating the source.

## 2. Input files

Most read-recovery commands require the following. `gene-resolve` and `gene-tree` instead use `--gene-input` and `-o`, without `-f/-r`:

- `-f FILE`: tab-delimited sample table;
- `-r DIR`: reference-sequence directory;
- `-o DIR`: output directory.

### 2.1 Sample table

UCE extraction requires three fields (sample ID, R1 and R2) and distinct mate files. Two columns remain valid for workflows that accept single-end input.

```text
Sample_A	/data/reads/Sample_A_R1.fq.gz	/data/reads/Sample_A_R2.fq.gz
Sample_B	/data/reads/Sample_B_R1.fq.gz	/data/reads/Sample_B_R2.fq.gz
Sample_C	/data/reads/Sample_C_R1.fq.gz	/data/reads/Sample_C_R2.fq.gz
```

Absolute paths are recommended. Sample names must be unique. For `population`, optional `population` and `batch` fields may follow R2; leave the R2 field empty for single-end samples with metadata. Population analysis writes a manifest linking the original names to internal directory and VCF sample IDs.

Use a dedicated directory per analysis. Native `uce` extraction supports per-sample `--resume`. Keep the original command and table path. After interruption or appending rows, repeat the command with `--resume`. TipSeek checks software, options, references, original row numbers and sample names, canonical read paths, sizes and modification times, and registered outputs. Do not remove or reorder rows. If completed results fail verification, use a fresh directory. Other supported workflows still require a successful whole run. Standalone mito, profiling, population, te, RAD, gene-resolve and gene-tree reject generic resume. Use `--population-start-at` for population analysis.

```bash
cli/tipseek uce -f samples.tsv -r references -o output -p auto \
  --memory 6G --workflow-profile --flank-stats
```

`--memory` and `--flank-stats` (originally `--uce-flank-stats`) apply only to native `uce` extraction, equivalent to `filter assemble --assembly-mode uce`. Supply an integer with M, MiB, G or GiB, minimum 256 MiB. Detection is automatic by default. The smaller of available and requested memory allows one job per GiB and one CPU unit per 512 MiB, with a minimum of one of each. Filter banks share at most half the budget, capped at 4096 MiB each. The scheduler rechecks availability between jobs. Indexes, assembly graphs and other allocations can push total RSS above the scheduling budget.

`cli/tipseek --version [--verbose]` · `cli/tipseek filter --help` · `cli/tipseek assemble --help`

### 2.2 Reference directory

Use one FASTA file per locus; the file name becomes the locus name. A file may contain one or several reference sequences:

```text
references/
  uce-0001.fasta
  uce-0002.fasta
```

### 2.3 Recover SCOs from an Exon run

**Standard** is the default for `tipseek sco`. It reuses cached alignments and paired reads assigned to each family. **Sensitive** also checks other reference proteins and scans the full paired library to recover more missing sequence. Both reuse the original annotation.

```bash
cli/tipseek sco --run exon_out -o sco_standard -p auto
cli/tipseek sco --run exon_out -o sco_sensitive --sensitive \
  --panel family_references --library libraries.tsv -p auto
```

Starting with v1.7.9, Standard and Sensitive use Read Rescue V2 automatically. Strict and adaptive recovery share six-frame translations while evaluating conflicts and counting read support independently. No command changes are needed.

Starting with v1.7.8, set `export TIPSEEK_LIBRARY_CACHE="$PWD/library_cache"` before the first Sensitive run to [reuse recruited pairs](../../docs/exon_EN.md#optional-sensitive-library-cache) with the same libraries and panel. This cache is off by default. Choose a private directory outside the run because it contains sample sequences. Keep the original reads. Set `TIPSEEK_SCO_PROFILE=1` to see sample-level hits. Run `unset TIPSEEK_LIBRARY_CACHE` to disable the cache.

Keep `exon_out/gene/`, `exon_out/exon/` and each sample’s `filtered_pe/` until replay finishes. Use a new output directory outside the original run. Results go to `sco/<family>.fasta`. Missing bases and unresolved conflicts remain N.

Sensitive requires a tab-separated table with a header and one row per sample. Match the directory names in `exon_out/gene/samples/` exactly. Use absolute FASTQ paths or paths relative to the table. Replace `1_Sample` and the example paths with your own.

```bash
printf 'sample\tread1\tread2\n1_Sample\treads/R1.fq.gz\treads/R2.fq.gz\n' > libraries.tsv
```

The panel is optional for Standard and required for Sensitive. Supply one nucleotide FASTA per family to include targets without candidates. Use the same panel and backbone when comparing modes. Sensitive can introduce additional disagreements. Greater coverage alone cannot establish orthology.

`cli/tipseek sco --help` · [SCO](../../docs/exon_EN.md#sco)

### 2.4 Compact storage for paired FASTQ

Gene and Exon default to `--read-storage gm2`. To use [TSR](../../docs/filter_EN.md), add `--read-storage tsr` to the full run or to each separate filter, refilter and assembly step. Use a fresh directory when switching formats.

```bash
cli/tipseek exon --read-storage tsr -f samples.tsv -r family_references -o exon_out -p auto
cli/tipseek export-fastq --sample exon_out/1_S1 -o exported_S1
```

Export is optional. Use the actual sample directory name. Headers use GM2-style family-local numbers. Keep both `filtered_pe/reads.tsr` and `filtered/reads.keep` for export. SCO detects the read format automatically, so omit `--cleanup-intermediates` if you plan to reconstruct SCOs. Sensitive additionally requires the original paired library.

Full Exon runs can store normalized GFF3 and raw alignments in [TSA archives](../../docs/exon_EN.md). The default `--annotation-storage files` keeps individual files. SCO detects either layout. To export a family, replace geneA with its ID and choose a new destination outside the run.

```bash
cli/tipseek exon --annotation-storage tsa -f samples.tsv -r family_references -o exon_tsa -p auto
cli/tipseek export-annotation --run exon_tsa --family geneA --type gff3 -o geneA_export
```

To reuse protein projections across commands, set `TIPSEEK_PROJECTION_CACHE` to the same trusted, writable directory outside the run and output directories before running Exon and SCO. The disk cache is off by default. See [projection reuse and hit rates](../../docs/exon_EN.md#reuse-protein-projections).

The Linux package automatically enables [miniprot Batch V5](../../docs/exon_EN.md#optional-miniprot-batching) with a separate installation of miniprot 0.18-r281. Keep `cli/` and `optional/` together. Set `TIPSEEK_MINIPROT_BATCH=off` to run candidates individually. If batching fails, TipSeek tries the packaged V4 fallback when available, then individual calls. Run `unset TIPSEEK_MINIPROT_BATCH` to restore automatic discovery.

## 3. Subcommands and default workflows

<a id="workflow-shortcuts"></a>

### Workflow shortcuts

Use `--workflow-profile` with `gene`, `exon`, `uce` or `sco` to [inspect timings, memory use, storage and cache activity](output.md#performance).

For Gene or Exon, [MainFilter V4](../../docs/filter_EN.md#mainfilter-index) records index construction or reuse in `performance/mainfilter.tsv`. To share a dictionary across output directories, use `--reuse-reference-cache --reference-cache-dir PATH` with the same reference and k-mer length.

Put the workflow name first. `tipseek --help` lists commands. `tipseek help exon` and `tipseek exon -h` show common options. Use `tipseek exon --help-all` for the module's advanced options or `tipseek --help-all` for the global index.

```bash
cli/tipseek --help
cli/tipseek help exon
cli/tipseek exon --help-all

cli/tipseek gene -f samples.tsv -r refs -o genes -p auto
cli/tipseek exon -f samples.tsv -r refs -o exons --proteins proteins -p 8
cli/tipseek uce -f samples.tsv -r probes -o loci --flank-stats
cli/tipseek profile -f samples.tsv -r markers.fasta -o support
cli/tipseek its2 -f samples.tsv -r markers.fasta -o copies --copy-mode host
cli/tipseek sco --run exons -o standard
cli/tipseek sco --run exons -o sensitive --sensitive --panel refs --library pairs.tsv
```

| Shortcut | Equivalent invocation | What to expect |
| --- | --- | --- |
| `gene` | `--assembly-mode gene` | Same as omitting the mode. Produces family candidates. |
| `exon` | `--assembly-mode exon` | Uses translated references unless matching protein files are supplied. |
| `uce` | `filter assemble --assembly-mode uce` | Stops after extraction. Keep bare `--assembly-mode uce` to include `combine` and `tree`. |
| `profile` | `profile` / `profiling` / `its2` | Marker support with Themisto. |
| `its2 --copy-mode host` | `profiling --profile-copy-mode host` | Specify `host` or `symbiont` and provide distinct R1 and R2 files. |
| `sco --sensitive` | `sco --mode sensitive` | Reuses an Exon run. Requires a reference panel, a paired library TSV and a fresh output directory. Standard remains the default. |

Use each option once. For example, `exon --flank` expands to `--gene-flank` and `mito --flank` to `--mito-flank`. For Exon, `--proteins`, `--backend` and `--backbone-id` select the protein directory, annotation backend and SCO reference ID. The ID differs from the `sco --backbone` manifest. The `-p auto` budget and defaults for `--read-storage gm2` and `--annotation-storage files` are unchanged.

For a custom stage chain, keep the original syntax below. Do not append stages or `--assembly-mode` to the new workflow names. To resume an existing run, keep the original argument order and add `--resume` where supported.

### Stage commands and existing workflows

Stage subcommands can be listed in execution order. Standalone workflows such as `mito`, `rad`, `population`, and `te` select their own fixed plans:

| Subcommand | Function |
| --- | --- |
| `sco` | Recover SCOs from an Exon cache into a separate directory |
| `export-fastq` | Export selected paired or individual reads from a TSR sample as per-family FASTQ |
| `filter` | Recruit reads using reference k-mers |
| `profile` / `profiling` / `its2` | Reference-level marker support, with optional ITS2 multi-copy recovery |
| `refilter` | Refine per-locus read assignment and filtering |
| `assemble` | Assemble target sequences with the wDBG assembler |
| `gene-resolve` | Align candidates, infer gene trees, and select strict one-to-one clades |
| `gene-tree` | Infer a species tree from strict or multicopy gene trees |
| `mito` | Recover and validate an ordinary circular animal mitochondrial genome |
| `rad-probe` / `rad` / `rad-validate` | Build paired-arm probes, recover WGS arms, and write a validated RAD matrix |
| `te` | Discover, curate, annotate, and quantify conservative repeatome units from short reads |
| `population` | Build a cohort UCE reference and generate SNP, PCA, and ADMIXTURE results |
| `consensus` | Generate consensus sequences at heterozygous sites |
| `trim` | Remove flanks relative to reference sequences |
| `combine` | Merge samples, align loci, clean sequences, and filter alignment columns |
| `tree` | Infer coalescent or concatenated trees |
| `stats` | Summarize UCE recovery and optionally generate heatmaps |

When no subcommand is given, `--assembly-mode` selects one complete recovery workflow:

- `--assembly-mode gene` (default) recruits, refilters, and assembles nuclear gene-family candidates, then writes cohort summaries under `<output>/gene/`;
- `--assembly-mode exon` runs the same candidate recovery, derives reference proteins from coding nucleotide family baits by default, and uses the selected annotation backend (miniprot by default) to write structurally validated output under `<output>/exon/`; `--gene-protein-reference` is an optional per-family override and is needed only when no reading frame can be established reliably;
- `--assembly-mode uce` is for UCE recovery from genome skimming or target capture; it runs `filter assemble combine tree`. The fused UCEFilter already includes refilter semantics and omits `trim` so newly recovered UCE flanks are not cut back to the reference interval;
- `profiling` runs one recruitment step followed by Themisto pseudoalignment and reference-level support reporting; it is assembly-free by default; `--profile-copy-mode host|symbiont` enables ITS2 recovery. It does not run downstream phylogenetic steps.

Default gene-mode example:

```bash
cli/tipseek \
  -f /home/user/project/samples.tsv \
  -r /home/user/project/references \
  -o /home/user/project/output \
  -p 8
```

## 4. Recovery and marker-analysis workflows

### 4.1 UCE

UCE mode recovers UCE cores and read-supported flanks from genome-skimming or target-capture reads. The fused `ucefilter` performs recruitment, run-k verification, and adaptive per-locus selection in one scan. Low-depth loci pass through, while only saturated loci have redundant core evidence reduced with bait/contig-edge overhang ladders protected; final per-locus FASTQ is written directly. A complete paired-end fragment is retained atomically, with no GM2 or candidate FASTQ. The default workflow skips `trim` to preserve recovered flanks.

Optional `--uce-alignment-shadow` collects bounded internal alignment evidence without changing adaptive read selection. It is disabled by default.

The following command also combines loci and builds a tree. For extraction alone, use `cli/tipseek uce -f samples.tsv -r references -o output -p 8`.

```bash
cli/tipseek --assembly-mode uce \
  -f samples.tsv -r references -o output -p 8
```

For assembly behavior, backend selection, rescue, cache semantics, and QC, see the [Assembler chapter](../../docs/assembler_EN.md). Use this manual for option definitions and the [output guide](output.md) for file fields.

### 4.2 Marker profiling

Profiling performs one recruitment followed by Themisto pseudoalignment and reference-level support reporting; it is assembly-free by default. It requires one `.fa` or `.fasta` marker library. `--profile-group-map` is optional and adds a group annotation column.

```bash
cli/tipseek profile \
  -f samples.tsv -r marker_reference.fasta \
  -o output -p 8
```

Use `--copy-mode host|symbiont`, `--group-map TSV` and `--decoy FASTA` with `profile` or `its2`. The original `profiling` command retains the `--profile-` prefix on these options. Copy recovery requires distinct paired R1/R2 files and retains unresolved sequences. Use `--reference-cache-dir` to share indices and `-p` to set sample concurrency. Themisto must be on PATH. Former profiling threshold/k-mer, tool-path, dedicated cache and force-rebuild flags are rejected; defaults remain k=21, threshold=0.8, relevant fraction=0.5 and index memory=2 GB. See the chapter below for migration and interpretation.

Inputs, decoys, cache control, QC, and quantitative interpretation are in the [Profiling chapter](../../docs/profiling_EN.md).

### 4.3 Gene-family recovery and resolution

The default invocation is the complete gene-candidate workflow: one bait FASTA defines one family and may contain multiple species. It retains candidate contigs and does not directly claim single-copy status. Both `--assembly-mode exon` and the v1.8.0 shortcut `exon` add protein-guided structural annotation.

```bash
cli/tipseek -f samples.tsv -r family_reference -o gene_output -p 8
cli/tipseek exon \
  -f samples.tsv -r family_reference -o exon_output -p 8
cli/tipseek gene-resolve --gene-input exon_output/exon -o gene_resolved -p 8
```

See the [exon annotation guide](../../docs/exon_EN.md) for automatic translation, optional protein overrides, model QC, validated N-padding, and output fields.

`gene-resolve` requires MAFFT and IQ-TREE; `--gene-taper correction_multi.jl` enables optional masking. It applies pre-alignment QC by distinct-sample occupancy and `--gene-min-aa-length` (30 aa by default), then post-alignment QC by occupancy and `--gene-min-effective-codon-sites` (30 by default); see `occupancy_qc.tsv`. `--gene-ufboot` must be `0` (default) or `>=1000`. `family_qc.tsv` is alignment QC for post-QC families, while `tree_selection_qc.tsv` records selected strict clades and occupancy.

```bash
cli/tipseek gene-tree --gene-input gene_resolved -o species_strict -p 8 \
  --gene-species-mode strict --gene-aster astral
cli/tipseek gene-tree --gene-input gene_resolved -o species_multi -p 8 \
  --gene-species-mode multicopy --gene-aster astral
```

The strict route supplies one leaf per sample to ASTER2. The multicopy route also supplies the candidate-to-sample map. Both require ASTER2 `astral`.

### 4.4 TE / repeatome

`te` is a complete standalone workflow and does not require `-r`. It uses a four-field manifest, `taxon_id sample_id read1 read2` (omit the fourth field for single-end data), and runs `discover → curate → annotate → quantify`.

```bash
cli/tipseek te -f te_samples.tsv -o te_output -p 32
```

`--te-library` optionally supplies a classified `name#Class/Subclass` FASTA. Annotation never merges EQs and does not replace complete-TE annotation. See the [TE / repeatome chapter](../../docs/te_EN.md) for thresholds, rerun rules, and output interpretation.

### 4.5 Animal mitochondria

`mito` is a standalone workflow for ordinary single-circular animal mitochondrial genomes. It combines bait and accepted-contig seeds, increases the read budget adaptively, and reports a circle only when overlaps or unique read-graph bridges plus junction reads support every join. It never fills a gap from the reference or with `N`.

```bash
cli/tipseek mito \
  -f samples.tsv -o mito_output \
  -r mitochondrial_reference.gb
```

See the [mitochondrial guide](../../docs/mitochondria_EN.md) for scope, circularity criteria, adaptive stopping, and outputs.

### 4.6 RAD augmentation

The RAD route keeps R1 and R2 restriction-site arms independent. `rad` never infers the unsequenced insert, and only `rad-validate` promotes samples whose two arms independently pass breadth, identity, and own-locus specificity checks.

```bash
cli/tipseek rad-probe --ipyrad-loci assembly.loci -o rad_probe
cli/tipseek rad --rad-probe rad_probe/rad_reference \
  -f wgs_samples.tsv -o rad_out -p auto
cli/tipseek rad-validate --rad-probe rad_probe/rad_reference \
  --rad-recovery rad_out/rad_recovery -o rad_validate_out
```

See the [RAD guide](../../docs/rad_EN.md) for probe construction, fallback recruitment, validation, and interpretation.

## 5. Population-genetic analysis

### 5.1 Scope and example

`population` uses multiple completed UCE assemblies and their original reads to create a cohort pseudo-reference, joint VCF, PCA, and ADMIXTURE inputs. Each sample must retain `uce_assembly_summary.csv`, accepted contigs in `results/`, and the reads listed in the sample table.

```bash
cli/tipseek population \
  -f /home/user/project/samples.tsv \
  -r /home/user/project/references -o output -p 8 \
  --assembly-mode uce --engine pseudoref \
  --population-admixture-k-min 2 --population-admixture-k-max 6
```

For pseudo-reference strategies, stage restarts, SNP panels, and required QC, see the [Population workflow guide](../../docs/population_EN.md). Individual missingness, heterozygosity, and pairwise PI_HAT are written under `population/structure/qc/`; use `--skip-relatedness-qc` for large cohorts. Use `--population-start-at` only with validated outputs from the requested stage.

## 6. Staged-run examples

Rebuild only a concatenated tree from existing results:

```bash
cli/tipseek tree \
  -f samples.tsv -r references -o output \
  -m concatenation --phylo-program iqtree
```

Generate consensus sequences, trim them to references, and combine them:

```bash
cli/tipseek consensus trim combine \
  -f samples.tsv -r references -o output \
  -c 0.75 -ts consensus -tm all -tr 0.5 \
  -cs trimmed
```

Generate tables from existing UCE results without plotting heatmaps:

```bash
cli/tipseek stats \
  -f samples.tsv -r references -o output \
  --stats-no-heatmap
```

## 7. Parameter reference

The tables below list the main public options and current defaults. Run `cli/tipseek --help-all` for the complete option index.

### 7.1 General input and parallelism

| Option | Description |
| --- | --- |
| `-f FILE` | Sample table; required |
| `-r DIR` | Reference-sequence directory; required |
| `-o DIR` | Output directory; required |
| `-p INT\|auto` | Shared CPU budget; default `auto`. Auto counts affinity/cpuset-allowed physical cores and applies cgroup or scheduler limits; an integer overrides detection. |

### 7.2 Read filtering and refiltering

| Option | Description |
| --- | --- |
| `-kf INT` | Filter k-mer size; default `23` in UCE mode and `31` otherwise |
| `-s, --step-size INT` | Read-scanning step; default `4` |
| `--max-reads INT` | Maximum million reads processed per file; `0` means unlimited |
| `--reuse-reference-cache` | Reuse validated filter and gene-assembler reference k-mer caches |
| `--reference-cache-dir DIR` | Reference-cache directory; default `output/.gm2_reference_cache`; requires the preceding option |
| `--depth-low-water-mark INT` | Below this depth, attempt relaxed read recruitment; default `50` |
| `--depth-limit INT` | Maximum depth processed during refiltering; default `768` |
| `--file-size-limit INT` | Refiltering file-size limit; default `6` |

### 7.3 Assembly and UCE options

| Option | Description |
| --- | --- |
| `-ka INT` | Assembly k-mer size; default `0` for automatic estimation |
| `--min-ka INT` / `--max-ka INT` | Automatic-estimation range; defaults `21` / `51` |
| `-e, --error-threshold INT` | k-mer error threshold; default `2` |
| `-sb, --soft-boundary VALUE` | Integer, `auto`, or `unlimited`; default `auto` |
| `-i, --search-depth INT` | Search depth; default `4096` |
| `--min-coverage INT` | Minimum contig read depth; default `0` |
| `--assembler-implementation MODE` | `auto` (default), `original-rust` for `gene`/`exon`, or `uce-rust` for UCE; an explicit backend must match the selected mode |
| `--assembler-read-chunk-size INT` | Reads loaded per Rust assembler batch; default `8192` |
| `--assembler-kmer-count-threads INT` | K-mer sorting/counting workers per locus; default `0` selects automatically |
| `--assembler-graph-format MODE` | Optional graph output: `none` (default), `gfa`, `dot`, or `both` |
| `--assembly-mode MODE` | `gene`, `exon`, or `uce`; default `gene` |
| `--assembly-mode uce` | Defaults to k=23/step=4, automatic sensitive recruitment, one bounded rescue round, and fixed safe backbone/QC settings |
| `--uce-recruit-mode fast\|auto` | Recruitment policy; default `auto` in UCE mode and `fast` otherwise |
| `--uce-rescue-reads` | Explicitly enable fixed-k=21 bounded rescue; retained for compatibility because UCE mode enables it by default |
| `--no-uce-rescue-reads` | Disable the default UCE rescue stage |
| `--uce-rescue-rounds 1\|2` | Number of rescue rounds; default `1` |
| `--uce-rescue-inverted-repeat-min-bp INT` | Revert a locus when the current rescue round newly introduces an exact inverted repeat of at least this length; default `150`, `0` disables |
| `--uce-rescue-reverse-reuse-reference-scale FLOAT` | Experimental: scale the reference bonus for a node whose reverse complement is already present in either assembly arm; range `0`--`1`, default `1.0` (disabled), with read depth unchanged |

### 7.4 Exon annotation options

| Option | Description |
| --- | --- |
| `--gene-protein-reference DIR` | Optional per-family `.faa` overrides; matching stems replace automatic translation while other families remain auto-derived |
| `--gene-miniprot PATH` | miniprot executable; default `miniprot`, version 0.18 or later required |
| `--gene-exon-backend NAME` | Independent exon annotation backend: `miniprot` (default) or `exonerate-rs`; Exonerate is resolved through PATH without a path argument |
| `--gene-exonerate-shadow` | Optional exonerate-rs comparison using the current environment’s PATH, with no path argument; miniprot remains authoritative; disabled by default |
| `--gene-max-intron INT` | Maximum intron passed to the selected backend; default `50000` |
| `--gene-min-model-coverage FLOAT` | Minimum protein coverage for a normal partial model; default `0.20`. Padding trials alone allow a one-residue discretization margin. |
| `--gene-complete-coverage FLOAT` | Minimum complete-model coverage; default `0.80`, with both protein termini also required |
| `--gene-fragment-padding INT` | Ns inserted only for unique complementary-fragment reannotation; default `100`, `0` disables the attempt |
| `--gene-sco-reference ID` | Select a uniquely matching reference record for the SCO backbone; default: cohort-wide automatic selection |
| `--gene-reads-root DIR` | Workflow root with per-sample recruited paired reads; defaults to the current workflow output |
| `--gene-flank INT` | Observed bases added on each side in `genes_flanked/`; default `0`, never adds Ns |

Padding candidates remain unresolved unless reannotation yields one unique complete model with the entire synthetic interval inside an intron and outside every exon. See the [exon guide](../../docs/exon_EN.md).

### 7.5 Population options

| Option | Description |
| --- | --- |
| `--engine MODE` | `pseudoref` (default), legacy `panref`, or `panrefv2`; the latter two use the per-locus bait directory supplied with `-r` |
| `--population-panrefv2-include-low-confidence` | Also write `short` or `low_sample_support` PanRefV2 loci to the mapping FASTA; default keeps only `pass` |
| `--population-reference-strategy MODE` | `pseudoref` only: `sqcl-longest` (default) or `supported` |
| `--population-reference-fasta FILE` | Use a fixed external FASTA as the cohort reference; it is copied into `population/reference/` and has no per-sample contribution table |
| `--population-min-mapq INT` / `--population-min-baseq INT` | Minimum MAPQ / base quality; defaults `20` / `20` |
| `--population-min-dp INT` / `--population-min-gq INT` | Set lower-quality genotypes to missing; defaults `5` / `20` |
| `--population-min-qual FLOAT` | Minimum site QUAL; default `20` |
| `--population-min-call-rate FLOAT` | Minimum non-missing genotype fraction; default `0.8` |
| `--population-min-mac INT` | Minimum minor allele count; default `2` |
| `--population-ld-window INT` / `--population-ld-step INT` | LD-pruning window and step; defaults `50` / `5` SNPs |
| `--population-ld-r2 FLOAT` | LD-pruning r² threshold; default `0.2` |
| `--population-admixture-k-min INT` / `--population-admixture-k-max INT` | ADMIXTURE K range; defaults `2` / `6`; maximum K is capped at sample count |
| `--population-admixture-cv INT` | ADMIXTURE CV folds; default `10`, capped at sample count |
| `--population-start-at STAGE` | Start at `reference` (default), `mapping`, `calling`, or `selection`; later stages reuse validated existing reference, BAM, or filtered VCF outputs |
| `--population-stop-after STAGE` | Stop after `reference`, `mapping`, `calling`, or `selection`; default `selection` |
| `--population-skip-mark-duplicates` | Skip samtools duplicate marking |
| `--population-skip-plink` | Omit PLINK, PCA, LD-pruned, and ADMIXTURE outputs |
| `--population-skip-admixture` | Generate PLINK and PCA without running ADMIXTURE |
| `--population-minibwa PATH` | minibwa executable; default `minibwa` |
| `--population-samtools PATH` | samtools executable; default `samtools` |
| `--population-bcftools PATH` | bcftools executable; default `bcftools` |
| `--population-plink PATH` | PLINK 1.9 executable; default `plink` |
| `--population-admixture PATH` | ADMIXTURE executable; default `admixture` |

Cache receipts reject stale or legacy outputs without validated completion records. Restart at `calling` after changing genotype/site filters to reuse raw joint calls; restart at `selection` for panel-only changes. Changing reference inputs requires restarting at `reference`. See the [Population guide](../../docs/population_EN.md) for identity checks and resource budgeting.

### 7.6 Consensus, trimming, and combining

| Option | Description |
| --- | --- |
| `-c, --consensus-threshold FLOAT` | Consensus threshold; default `0.75` |
| `-ts, --trim-source SOURCE` | `assembly` or `consensus`; default is the preceding stage's output |
| `-tm, --trim-mode MODE` | `all`, `longest`, `terminal`, or `isoform`; default `terminal` |
| `-tr, --trim-retention FLOAT` | Reference-trimming retention fraction; default `0` |
| `-cs, --combine-source SOURCE` | `assembly`, `consensus`, or `trimmed`; default is the preceding stage's output |
| `-cd, --clean-difference FLOAT` | Maximum acceptable pairwise alignment difference; default `1.0` |
| `-cn, --clean-sequences INT` | Minimum sequences per alignment; default `0` |
| `--msa-program PROGRAM` | `clustalo` or `mafft`; default `mafft` |
| `--msa-threads INT` | Threads per MSA job; default `1` and cannot exceed `-p` |
| `--alignment-filter PROGRAM` | `trimal`, `alifilter`, or `none`; default `trimal` |
| `--filter-processes INT` | Concurrent alignment-filter jobs; default equals `-p` |
| `--alifilter-model MODEL` | AliFilter model specification or `model.json` path |
| `--strict-combine-errors` | Stop when any locus fails alignment, cleanup, or filtering |
| `--no-alignment` | Skip multiple-sequence alignment |
| `--no-trimal` | Deprecated alias for `--alignment-filter none` |

### 7.7 Tree inference and statistics

| Option | Description |
| --- | --- |
| `-m, --tree-method METHOD` | `coalescent` or `concatenation`; default `coalescent` |
| `-b, --bootstrap INT` | Bootstrap replicates; default `1000` |
| `--phylo-program PROGRAM` | `raxmlng`, `iqtree`, `fasttree`, or `veryfasttree`; default `fasttree` |
| `--stats-no-heatmap` | Do not generate UCE statistics heatmaps |
| `--stats-count-input-reads` | Count input FASTQ reads for `InputReads` and `PctFiltered`; slow on large datasets |

Fractional thresholds use decimals from `0` to `1`. Before changing filters on a full dataset, run a small test with defaults and inspect intermediate VCFs, mapping QC, and locus occupancy.

Exon annotation audits recruited paired reads under the workflow output; `--gene-reads-root DIR` selects another workflow root. `-p` controls SCO-level task-queue concurrency (up to 64), with one thread per candidate. See [exon mode](../../docs/exon_EN.md).

`--gene-sco-reference ID`: select the within-SCO reference coordinate backbone. `exon/sco/<SCO>.fasta` has one composite sequence per sample, with missing/conflicting bases masked as N; it is not a validated complete or single-copy CDS.
