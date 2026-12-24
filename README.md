<p align="center">
  <img src="docs/images/tipseek_logo.png" alt="TipSeek logo" width="760">
</p>

# TipSeek

**Fast, lightweight recovery of phylogenetic markers from short reads**

[![CI](https://github.com/GUIBA-EX/TipSeek/actions/workflows/ci.yml/badge.svg?branch=master)](https://github.com/GUIBA-EX/TipSeek/actions/workflows/ci.yml)
[![CodeQL](https://github.com/GUIBA-EX/TipSeek/actions/workflows/codeql.yml/badge.svg?branch=master)](https://github.com/GUIBA-EX/TipSeek/actions/workflows/codeql.yml)
[![Latest release](https://img.shields.io/github/v/release/GUIBA-EX/TipSeek?display_name=tag)](https://github.com/GUIBA-EX/TipSeek/releases/latest)
[![Rust: 1.100.1](https://img.shields.io/badge/Rust-1.100.1-orange)](Cargo.toml)
[![License: GPL-3.0-or-later](https://img.shields.io/badge/License-GPL--3.0--or--later-blue.svg)](LICENSE)

**English** · [中文](README_ZH.md) · [Download](https://github.com/GUIBA-EX/TipSeek/releases/latest) · [User guide](manual/EN_US/command_line.md) · [Changelog](CHANGELOG.md) · [Report an issue](https://github.com/GUIBA-EX/TipSeek/issues)

TipSeek recovers ultraconserved elements (UCEs) and their flanking sequences, nuclear genes and animal mitochondrial genomes from genome skimming or target capture data. It recruits reads for each target and assembles them locally, so you can start with FASTQ files and skip whole-genome assembly.

## Choose a workflow

Run `cli/tipseek --help` to list workflows, `cli/tipseek help exon` for common options and `cli/tipseek exon --help-all` for the full list. Existing commands and stage chains still work. See the [v1.8.3 command reference](manual/EN_US/command_line.md#workflow-shortcuts) for equivalent commands.

| Goal | Command | Main output |
| --- | --- | --- |
| [Recover UCEs and flanks](docs/assembler_EN.md) | `uce` | Contigs, locus support and sample summaries |
| [Recover nuclear genes](docs/gene_EN.md) | `gene` (default) | Candidate sequences by sample and gene family |
| [Annotate exons and introns](docs/exon_EN.md) | `exon` | Coding sequences, exon boundaries and GFF3 annotations |
| [Reconstruct single-copy orthologs (SCOs)](docs/exon_EN.md#sco) | `sco` | Sequences in reference coordinates and conflict reports |
| [Assemble animal mitogenomes](docs/mitochondria_EN.md) | `mito` | Circular or partial assemblies and supporting evidence |

![TipSeek workflows and extensions to the GeneMiner2 gene assembly core](docs/assets/tipseek-vs-geneminer2-innovations.png)

## Installation

### Linux x86_64

The [v1.8.3 binary package](https://github.com/GUIBA-EX/TipSeek/releases/tag/v1.8.3) requires glibc 2.39 or later, libgcc and zlib. Keep `cli/` and `optional/` together. The package includes ISA-L for gzip input. Set `TIPSEEK_DISABLE_ISAL=1` to use zlib-ng or system zlib. MainFilter automatically selects the supported CPU instructions.

[miniprot Batch V5](docs/exon_EN.md#optional-miniprot-batching) speeds up Exon refinement by reusing protein seeds and seeds from identical intervals within a candidate. If a batch fails, TipSeek retries it with the bundled V4 helper, then calls miniprot individually if needed. Candidate ranking, scoring thresholds and worker allocation are unchanged.

[MainFilter V4](docs/filter_EN.md#mainfilter-index) can reuse existing v7 reference indexes. Use `--workflow-profile` to [inspect index timings and memory use](manual/EN_US/output.md#performance).

```bash
curl -fLO https://github.com/GUIBA-EX/TipSeek/releases/download/v1.8.3/TipSeek-v1.8.3-linux-x86_64.tar.gz
tar -xzf TipSeek-v1.8.3-linux-x86_64.tar.gz
cd TipSeek-v1.8.3-linux-x86_64
cli/tipseek --version
```

### Build from source

For a source build, install Git, Rust via rustup, a C/C++ compiler and the zlib development files. The workspace requires Rust 1.100.1 or later and pins 1.100.1 for reproducible builds. On Linux, install the optional ISA-L development headers before building to enable accelerated gzip input (Debian/Ubuntu package `libisal-dev`). When building a tagged release as shown below, rustup uses the toolchain pinned in that tag.

```bash
git clone --branch v1.8.3 --depth 1 https://github.com/GUIBA-EX/TipSeek.git
cd TipSeek
cargo run --locked -p xtask -- build
cli/tipseek --version
```

[MainFilter V3](docs/filter_EN.md#cache) rebuilds older dictionaries automatically for k from 16 to 32. Use separate cache directories when switching between versions.

TipSeek runs without Python. Some workflows call external programs. See the [dependency list](manual/EN_US/command_line.md) before starting an analysis.

## Quick start

Run the examples from the directory containing `cli/`. Replace the example paths with your own. This command creates a **headerless**, tab-separated sample table for one paired-end library.

```bash
printf 'S1\t%s\t%s\n' "$PWD/reads/S1_R1.fq.gz" "$PWD/reads/S1_R2.fq.gz" > samples.tsv
```

Add one row per sample. UCE extraction requires distinct R1 and R2 files. The default gene workflow also accepts single-end reads if you omit the third column. Use one FASTA file per UCE locus or nuclear gene family in the appropriate reference directory.

### 1. Recover UCEs and their flanks

`uce` runs `filter assemble --assembly-mode uce` and stops after extraction. This example also records flank lengths and resource use.

```bash
cli/tipseek uce \
  -f samples.tsv -r uce_references -o uce_out -p auto \
  --flank-stats --workflow-profile
```

Start with `uce_out/sample_summary.tsv` for recovery by sample and `uce_out/uce_flanks.tsv` for flank lengths. Each sample directory contains accepted contigs in `results/` and per-locus evidence in `uce_assembly_summary.csv`.

By default, TipSeek tries one round of read rescue. It uses sample reads to extend contigs and never fills missing bases from the probe. To include locus combination and tree inference, replace `cli/tipseek uce` with `cli/tipseek --assembly-mode uce` and remove `--flank-stats`. See [UCE options](manual/EN_US/command_line.md#73-assembly-and-uce-options) for the full command and dependencies.

### 2. Recover nuclear genes

```bash
cli/tipseek gene -f samples.tsv -r family_references -o gene_out -p auto
```

Check `gene_out/gene/family_summary.tsv` for recovered candidates. Multiple candidates can represent fragments of the same gene, so their count alone cannot establish copy number.

For paired FASTQ, add `--read-storage tsr` to a Gene or Exon run to keep recruited pairs and filtering decisions in two files per sample. GM2 remains the default. Keep both files for assembly and [FASTQ export](docs/filter_EN.md). Exon and SCO read the original pairs directly.

### 3. Annotate exons and introns

Exon mode includes gene recovery. You can start here if you need coding sequences or SCOs. Install **miniprot 0.18 or later** on your `PATH`, or install `exonerate-rs` and add `--backend exonerate-rs`.

To profile Gene or Exon runs, see [Refilter timings](docs/filter_EN.md#refilter-and-optional-timings) and [assembly timings](docs/gene_EN.md#optional-assembly-timings). The Linux x86_64 package includes an [optional batch helper](docs/exon_EN.md#optional-miniprot-batching) for a separate installation of miniprot 0.18-r281.

```bash
cli/tipseek exon \
  -f samples.tsv -r family_references -o exon_out -p auto
```

TipSeek translates coding nucleotide references by default. For references that contain introns, supply matching protein FASTAs with `--proteins DIR`. Look in `exon_out/exon/` for annotations. Keep `exon_out/gene/`, `exon_out/exon/` and each sample’s `filtered_pe/` for the next step.

The Linux package automatically enables [miniprot Batch V5](docs/exon_EN.md#optional-miniprot-batching) with a separate installation of miniprot 0.18-r281. Keep `cli/` and `optional/` together. Set `TIPSEEK_MINIPROT_BATCH=off` to run candidates individually.

SCO automatically shares reference coordinates across samples within a family. To [reuse projections across commands](docs/exon_EN.md#reuse-protein-projections), set `export TIPSEEK_PROJECTION_CACHE="$PWD/projection_cache"` before running Exon and SCO. The disk cache is off by default.

For [TSA storage](docs/exon_EN.md#optional-tsa-storage), add `--annotation-storage tsa` to a full Exon run to compress GFF3, raw alignments and logs by family. Separate files remain the default. Standard and Sensitive read either layout directly. Set `TIPSEEK_EXON_PROFILE=1` or `TIPSEEK_SCO_PROFILE=1` for [stage timings](docs/exon_EN.md#optional-annotation-and-sco-timings).

### 4. Reconstruct SCOs from an Exon run

**Standard** reuses the cached alignments and reads assigned to each family. Choose a new output directory outside the Exon run.

```bash
cli/tipseek sco --run exon_out -o sco_standard -p auto
```

**Sensitive** checks additional protein references and scans the full paired library for missing regions. Its library table **requires a header**. Use the exact directory names under `exon_out/gene/samples/` (here `1_S1`). Paths can be absolute or relative to the table.

```bash
printf 'sample\tread1\tread2\n1_S1\treads/S1_R1.fq.gz\treads/S1_R2.fq.gz\n' > libraries.tsv
cli/tipseek sco --run exon_out -o sco_sensitive --sensitive \
  --panel family_references --library libraries.tsv -p auto
```

Starting with v1.7.9, Standard and Sensitive use Read Rescue V2 automatically. Strict and adaptive recovery share six-frame translations while evaluating conflicts and counting read support independently. No command changes are needed.

Starting with v1.7.8, set `export TIPSEEK_LIBRARY_CACHE="$PWD/library_cache"` before the first Sensitive run to [reuse recruited pairs](docs/exon_EN.md#optional-sensitive-library-cache) with the same libraries and panel. This cache is off by default. Choose a private directory outside the run because it contains sample sequences. Keep the original reads.

To compare both modes on the same targets, also pass `--panel family_references` to Standard. Both modes write `sco/<family>.fasta` and `manifest/sco_recovery.tsv` under the new output directory. Missing bases and unresolved conflicts appear as `N`. Sensitive can recover more sequence, but additional calls may disagree across annotation backends. Check `sco_copy_qc/` before interpreting a sequence as a single ortholog. See the [SCO guide](docs/exon_EN.md#sco) for details.

### 5. Assemble an animal mitochondrial genome

Supply an annotated GenBank reference for a species expected to have a single circular mitochondrial chromosome.

```bash
cli/tipseek mito -f samples.tsv -r mitochondrial_reference.gb -o mito_out
```

If the default run cannot confirm a stable circle, it can exit with an error even when a partial contig is available. Check `mito_out/<sample>/mito/mitochondrial_assembly_summary.tsv` for the assembly status.

## Other workflows

| Guide | Command | Use |
| --- | --- | --- |
| [Population genetics](docs/population_EN.md) | `population` | Build a cohort reference, call variants and run PCA |
| [Marker profiling](docs/profiling_EN.md) | `profile` / `its2` | Assess marker support and recover ITS2 copies. Support alone does not identify a species |
| [RAD data](docs/rad_EN.md) | `rad-probe` → `rad` → `rad-validate` | Add whole-genome samples to RAD matrices and validate both arms |
| [Repetitive DNA](docs/te_EN.md) | `te` | Build a repeat library and estimate repeat abundance without a reference genome |

## Reproducibility

- Record `cli/tipseek --version --verbose` and keep the run manifests. File metadata checks can miss edits that preserve both size and modification time.
- To resume a native `uce` extraction run, repeat the same command with `--resume`. Keep the sample table at the same path. Append new rows without changing or reordering existing ones.
- For workflows that support cleanup, use `--cleanup-intermediates --cleanup-dry-run` to preview deletions. Finish SCO recovery before removing family reads.

See the [command-line guide](manual/EN_US/command_line.md), [output reference](manual/EN_US/output.md) and [filter guide](docs/filter_EN.md) for details.

## How to cite TipSeek

Cite the version you used. GitHub’s **Cite this repository** menu reads the [software citation](CITATION.cff).

> TipSeek contributors (2026). *TipSeek* (v1.8.3) [Software]. [GitHub](https://github.com/GUIBA-EX/TipSeek/releases/tag/v1.8.3).

## Acknowledgements and license

TipSeek’s reference-guided gene assembler builds on GeneMiner2. If you use that assembler, please also cite the original work.

Yu XY, Tang ZZ, Zhang Z, Song YX, He H, Shi Y, Hou JQ, Yu Y. 2026. **GeneMiner2**: Accurate and automated recovery of genes from genome-skimming data. *Molecular Ecology Resources* 26:e70111. [doi:10.1111/1755-0998.70111](https://doi.org/10.1111/1755-0998.70111)

TipSeek is distributed under [GPL-3.0-or-later](LICENSE). See [NOTICE](NOTICE) for third-party credits and licensing details.
