<p align="center">
  <img src="docs/images/tipseek_logo.png" alt="TipSeek logo" width="760">
</p>

# TipSeek

[![CI](https://github.com/GUIBA-EX/TipSeek/actions/workflows/ci.yml/badge.svg?branch=master)](https://github.com/GUIBA-EX/TipSeek/actions/workflows/ci.yml)
[![CodeQL](https://github.com/GUIBA-EX/TipSeek/actions/workflows/codeql.yml/badge.svg?branch=master)](https://github.com/GUIBA-EX/TipSeek/actions/workflows/codeql.yml)
[![Latest release](https://img.shields.io/github/v/release/GUIBA-EX/TipSeek?display_name=tag)](https://github.com/GUIBA-EX/TipSeek/releases/latest)
[![MSRV: 1.87](https://img.shields.io/badge/MSRV-1.87-orange)](rust-toolchain.toml)
[![License: GPL-3.0-or-later](https://img.shields.io/badge/License-GPL--3.0--or--later-blue.svg)](LICENSE)

**[中文](README.md)** · [Changelog](CHANGELOG.md) · [Report an issue](https://github.com/GUIBA-EX/TipSeek/issues)

TipSeek is a Rust-native toolkit for short-read recovery and analysis. Through one entry point, it performs reference-guided read recruitment, target assembly, evidence reporting, and cohort analysis for genome skimming, target capture, nuclear gene families, UCEs, animal mitochondria, RAD augmentation, and reference-free repeatomes. Release builds require no Python runtime.

**v1.6.13** adds Standard and Sensitive recovery through `tipseek sco`. Run `cli/tipseek --version --verbose` for build details.

## Beyond GeneMiner2

TipSeek retains the reference-guided gene-candidate core derived from GeneMiner2 and adds three independent capability groups under one entry point. Exon mode provides automatic protein references, structural annotation, and N-padding accepted only inside an intron. UCE mode provides fragment-aware fused recruitment, an automatic sensitive fallback, panel-wide unique-locus validation, and read rescue that can roll back per locus. Other native workflows cover mitochondrial circularity validation, PanRefV2/population analysis, RAD augmentation, profiling, and repeatomes. The routes share resource scheduling, manifests, and evidence tables without crossing their biological acceptance boundaries.

![TipSeek innovations beyond GeneMiner2](docs/assets/tipseek-vs-geneminer2-innovations.png)

## Workflows

In the table below, `tipseek` refers to the built `cli/tipseek` executable.

| Goal | Command | Main output |
| --- | --- | --- |
| Recover nuclear gene-family candidates | `tipseek` (default `gene` mode) | Per-sample candidates and cross-sample family summaries |
| Annotate exon/intron structure | `tipseek --assembly-mode exon` | Gene candidates, CDS, exons, introns, and supercontigs |
| Single-copy ortholog (SCO) recovery | `tipseek sco --run exon_out -o sco_out` | Reference-coordinate sequences, recovery statistics and conflicts |
| Recover UCE cores and read-supported flanks | `tipseek --assembly-mode uce` | UCE contigs, recovery summaries, and per-locus evidence |
| Recover animal mitochondria | `tipseek mito` | Closed, linear, or ambiguous structure call |
| Measure marker support | `tipseek profiling` | Reference-level support; optional ITS2 multi-copy recovery |
| Analyse UCE population data | `tipseek population` | Cohort reference, VCF, PCA, and related outputs |
| Add WGS samples to a RAD matrix | `tipseek rad-probe` → `tipseek rad` → `tipseek rad-validate` | Independent-arm recovery and strict matrix |
| Analyse a reference-free repeatome | `tipseek te` | Repeat library, annotation, and RPM |

All workflows share input validation, CPU scheduling, and run-state records while applying task-specific biological criteria. The UCE path uses fragment-aware hierarchical recruitment, independent core and terminal evidence budgets, PE-supported dual-graph assembly, and reversible per-locus rescue. Other workflows run only the steps needed for their inference target.

## Installation

See the [command-line guide](manual/EN_US/command_line.md) for complete dependencies and platform notes. Build from source:

```bash
git clone https://github.com/GUIBA-EX/TipSeek.git
cd TipSeek
cargo run -p xtask -- build
cli/tipseek -h
```

Build artifacts are written to `cli/` together with `SHA256SUMS` and `SBOM.spdx.json`.

## Quick start

The sample manifest is tab-delimited, with one `sample_id  R1  [R2]` record per line. Absolute paths are recommended.

```text
sample_1<TAB>/data/sample_1_R1.fastq.gz<TAB>/data/sample_1_R2.fastq.gz
sample_2<TAB>/data/sample_2_R1.fastq.gz<TAB>/data/sample_2_R2.fastq.gz
```

Each FASTA file in the reference directory defines one gene family or UCE locus.

```bash
# Default: recover nuclear gene-family candidates
cli/tipseek -f samples.tsv -r family_references -o gene_out -p auto

# Derive protein references from nucleotide baits, then annotate exon/intron structure
cli/tipseek --assembly-mode exon \
  -f samples.tsv -r family_references \
  -o exon_out -p auto
```

To use the independent backend, install `exonerate-rs` on PATH and add `--gene-exon-backend exonerate-rs` to the exon command; miniprot is then unnecessary. The default backend requires miniprot 0.18 or later.

## Recover SCOs from an Exon run

**Standard** is the default for `tipseek sco`. It reuses cached alignments and paired reads assigned to each family. **Sensitive** also checks other reference proteins and scans the full paired library to recover more missing sequence. Both reuse the original annotation.

```bash
cli/tipseek sco --run exon_out -o sco_standard -p auto
cli/tipseek sco --run exon_out -o sco_sensitive --mode sensitive \
  --panel family_references --library libraries.tsv -p auto
```

Keep `exon_out/gene/`, `exon_out/exon/` and each sample’s `filtered_pe/` until replay finishes. Use a new output directory outside the original run. Results go to `sco/<family>.fasta`. Missing bases and unresolved conflicts remain N.

The library table needs a `sample`, `read1`, `read2` header and IDs matching the `gene/samples/` directories. See the [SCO guide](docs/exon_EN.md#sco).

## Recover UCEs

```bash
cli/tipseek filter assemble \
  -f samples.tsv \
  -r uce_references \
  -o uce_out \
  -p auto \
  --assembly-mode uce
```

UCE mode defaults to k=23, step=4, `auto` recruitment, and one evidence-constrained rescue round. Use `--no-uce-rescue-reads` to disable rescue or `--uce-rescue-rounds 2` to request a second round. See the [command-line guide](manual/EN_US/command_line.md#73-assembly-and-uce-options) for all options.

Inspect these UCE outputs first:

- `<sample>/uce_assembly_summary.csv`: per-locus recovery status and support metrics;
- `<sample>/results/`: final accepted contigs;
- `<sample>/uce_recruit_passes.tsv` and `<sample>/uce_recruit_contig_probe_gate.tsv`: recruitment source, probe gates, and candidate state;
- `<sample>/uce_rescue_rounds.csv` and `<sample>/uce_rescue_summary.csv`: acceptance, trimming, or rollback in each rescue round.

## Evidence and interpretation boundaries

- TipSeek assembly and rescue are governed by read evidence. UCE rescue never fills gaps from the reference, and review-only cores cannot seed rescue.
- Candidate counts in `gene` and `exon` are assembly evidence, not allele counts or biological copy-number estimates.
- `mito` targets ordinary single-circular animal mitochondria. Short reads cannot reliably determine the copy number of exact repeats longer than the insert size, so unresolved cases remain linear or ambiguous.
- `profiling` reports compatibility between reads and references; it is not species identification or abundance estimation.
- RAD R1/R2 are independent restriction-site arms. WGS recovery alone does not demonstrate allele dropout; use the two-arm checks from `rad-validate`.

## Reproducible runs

- `workflow_manifest.tsv` records the command, version, key options, reference and sample-table metadata, and input-read metadata. Edits preserving file size and modification time can go undetected.
- Use a dedicated directory per analysis. Native UCE `filter assemble` supports per-sample `--resume`. Keep the original command and table path. After interruption or appending rows, repeat the command with `--resume`. TipSeek checks software, options, references, original row numbers and sample names, canonical read paths, sizes and modification times, and registered outputs. Do not remove or reorder rows. If completed results fail verification, use a fresh directory. Other supported workflows still require a successful whole run. Standalone mito, profiling, population, te, RAD, gene-resolve and gene-tree reject generic resume. Use `--population-start-at` for population analysis.
- `--workflow-profile` records timing and I/O without changing the analysis. `--cleanup-dry-run` previews removable intermediate files before cleanup.

## Documentation

| Topic | English | 中文 |
| --- | --- | --- |
| Installation, inputs, and options | [Command-line guide](manual/EN_US/command_line.md) | [命令行指南](manual/ZH_CN/command_line.md) |
| Output directories and tables | [Output reference](manual/EN_US/output.md) | [输出说明](manual/ZH_CN/output.md) |
| Filtering and caches | [Filter](docs/filter_EN.md) | [Filter](docs/filter_ZH.md) |
| Gene, exon, and UCE assembly | [Assembler](docs/assembler_EN.md) | [Assembler](docs/assembler_ZH.md) |
| Mitochondria | [Mito](docs/mitochondria_EN.md) | [Mito](docs/mitochondria_CN.md) |
| Gene, exon, RAD, and TE | [Gene](docs/gene_EN.md) · [Exon](docs/exon_EN.md) · [RAD](docs/rad_EN.md) · [TE](docs/te_EN.md) | [Gene](docs/gene_ZH.md) · [Exon](docs/exon_ZH.md) · [RAD](docs/rad_CN.md) · [TE](docs/te_ZH.md) |
| Population and profiling | [Population](docs/population_EN.md) · [Profiling](docs/profiling_EN.md) | [Population](docs/population_ZH.md) · [Profiling](docs/profiling_ZH.md) |

## Citation and licence

When using the GeneMiner2-derived gene assembler, also cite: Yu XY, Tang ZZ, Zhang Z, Song YX, He H, Shi Y, Hou JQ, Yu Y. 2026. **GeneMiner2**: Accurate and automated recovery of genes from genome-skimming data. *Molecular Ecology Resources* 26:e70111. [doi:10.1111/1755-0998.70111](https://doi.org/10.1111/1755-0998.70111)

TipSeek is released under [GPL-3.0-or-later](LICENSE). See [NOTICE](NOTICE) for the provenance of third-party and ported code.
