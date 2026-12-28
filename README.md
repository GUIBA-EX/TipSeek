<p align="center">
  <img src="docs/images/tipseek_logo.png" alt="TipSeek logo" width="760">
</p>

# TipSeek

**Fast, lightweight recovery of phylogenetic markers from short reads**

[![CI](https://github.com/GUIBA-EX/TipSeek/actions/workflows/ci.yml/badge.svg?branch=master)](https://github.com/GUIBA-EX/TipSeek/actions/workflows/ci.yml)
[![CodeQL](https://github.com/GUIBA-EX/TipSeek/actions/workflows/codeql.yml/badge.svg?branch=master)](https://github.com/GUIBA-EX/TipSeek/actions/workflows/codeql.yml)
[![Latest release](https://img.shields.io/github/v/release/GUIBA-EX/TipSeek?display_name=tag)](https://github.com/GUIBA-EX/TipSeek/releases/latest)
[![Rust: 1.100.1](https://img.shields.io/badge/Rust-1.100.1-orange)](rust-toolchain.toml)
[![License: GPL-3.0-or-later](https://img.shields.io/badge/License-GPL--3.0--or--later-blue.svg)](LICENSE)

**English** · [中文](README_ZH.md) · [Download](https://github.com/GUIBA-EX/TipSeek/releases/latest) · [User guide](docs/en/index.md) · [Changelog](CHANGELOG.md) · [Report an issue](https://github.com/GUIBA-EX/TipSeek/issues)

TipSeek recovers ultraconserved elements (UCEs) and their flanking sequences, nuclear genes and animal mitochondrial genomes from genome skimming or target capture data. It recruits reads for each target and assembles them locally, so you can start with FASTQ files and skip whole-genome assembly.

## Installation

[Download the v1.8.5 Linux x86_64 package](https://github.com/GUIBA-EX/TipSeek/releases/download/v1.8.5/TipSeek-v1.8.5-linux-x86_64.tar.gz), extract it and keep `cli/` and `optional/` together. It requires glibc 2.39 or later, libgcc and zlib. Check the installation with `cli/tipseek --version`.

To build from source, install [rustup](https://rustup.rs/), a C/C++ compiler and zlib development files. From the repository root, run the commands below. See [installation and dependencies](docs/en/installation.md).

```bash
cargo run --locked -p xtask -- build
cli/tipseek --version
```

## Quick start

Run any of these [examples](examples/README.md) from the directory containing `cli/` and `examples/`. Each uses bundled synthetic reads, creates a fresh directory and checks selected outputs byte for byte. The first two need only TipSeek and standard shell utilities. The third also needs miniprot 0.18-r281.

```bash
bash examples/01_UCE/run.sh
bash examples/02_Gene/run.sh
bash examples/03_Exon_SCO/run.sh
```

For your own paired reads, put one FASTA file per UCE target in `probes/`. The sample table is tab-separated with no header.

```bash
printf 'S1\t%s\t%s\n' "$PWD/reads/S1_R1.fq.gz" "$PWD/reads/S1_R2.fq.gz" > samples.tsv
cli/tipseek uce -f samples.tsv -r probes -o uce_out -p auto --flank-stats
```

Read `uce_out/sample_summary.tsv` for recovery by sample and `uce_out/uce_flanks.tsv` for the two flank lengths per locus. [UCE tutorial](docs/en/workflows/uce.md)

Generate an [offline HTML report](docs/en/report.md) from existing results. Compare samples in a heatmap, filter SCO families and export the selected matrix without rerunning the analysis.

```bash
cli/tipseek report -i uce_out -o uce.html
```

## Choose a workflow

| Goal | Command |
|---|---|
| [Recover UCEs and flanks](docs/en/workflows/uce.md) | `uce` |
| [Recover nuclear gene candidates](docs/en/workflows/gene.md) | `gene` (default) |
| [Annotate exons and introns](docs/en/workflows/exon.md) | `exon` |
| [Reconstruct single-copy orthologs](docs/en/workflows/sco.md) | `sco` |
| [Assemble animal mitogenomes](docs/en/workflows/mito.md) | `mito` |
| [Profile markers](docs/en/workflows/profile.md) or [recover ITS2 copies](docs/en/workflows/its2.md) | `profile`, `its2` |
| [Analyze populations](docs/en/workflows/population.md) | `population` |
| [Extend RAD matrices](docs/en/workflows/rad.md) | `rad-probe`, `rad`, `rad-validate` |
| [Analyze repeats](docs/en/workflows/te.md) | `te` |

![TipSeek workflows and extensions to the GeneMiner2 gene assembly core](docs/assets/tipseek-vs-geneminer2-innovations.png)

## Documentation and citation

Use `cli/tipseek --help` to list workflows and `cli/tipseek exon --help-all` to see every option for one workflow.

[Workflow guides](docs/en/index.md) · [Parameters and legacy commands](manual/EN_US/command_line.md) · [Output files](manual/EN_US/output.md) · [Troubleshooting](docs/en/troubleshooting.md)

Record the build with `cli/tipseek --version --verbose`. Cite the version of [TipSeek](CITATION.cff) that you used.

## Acknowledgements and license

TipSeek’s reference-guided gene assembler builds on GeneMiner2. If you use that assembler, please also cite the original work.

Yu XY, Tang ZZ, Zhang Z, Song YX, He H, Shi Y, Hou JQ, Yu Y. 2026. **GeneMiner2**: Accurate and automated recovery of genes from genome-skimming data. *Molecular Ecology Resources* 26:e70111. [doi:10.1111/1755-0998.70111](https://doi.org/10.1111/1755-0998.70111)

TipSeek is distributed under [GPL-3.0-or-later](LICENSE). See [NOTICE](NOTICE) for third-party credits and licensing details.
