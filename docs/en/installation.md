# Install TipSeek

[中文](../zh/installation.md) · [Workflows](index.md) · [Troubleshooting](troubleshooting.md)

## Linux x86_64

Get the Linux archive from [Releases](https://github.com/GUIBA-EX/TipSeek/releases). Extract it and keep `cli/` beside `optional/`. Use the archive that matches your documentation. The three self-checking examples are included starting with the v1.8.4 series. For earlier releases, use the examples from a current source checkout with its own build.

The Linux package targets glibc 2.39 or newer, libgcc and zlib. Use a source build on older systems. The bundled ISA-L library accelerates gzip reads when supported. Set `TIPSEEK_DISABLE_ISAL=1` to use the fallback.

## Source checkout

Install Git, [rustup](https://rustup.rs/), a C/C++ compiler and zlib development files. On Ubuntu the system packages include `build-essential` and `zlib1g-dev`. Install `libisal-dev` before building if you want ISA-L support. Rustup selects the toolchain recorded in `rust-toolchain.toml`.

```bash
git clone https://github.com/GUIBA-EX/TipSeek.git
cd TipSeek
cargo run --locked -p xtask -- build
cli/tipseek --version --verbose
bash examples/01_UCE/run.sh
```

For reproducibility, check out the tag for the release you used before building. Source builds can use individual miniprot calls or [build the optional helpers](../exon_EN.md#optional-miniprot-batching).

## Additional software

| Task | Tools |
|---|---|
| UCE extraction, Gene, Mito, RAD and TE | Start with the TipSeek binaries. See each workflow for required references |
| Exon and the Exon/SCO example | Install miniprot 0.18-r281 for batch support and exact example outputs. The Exon workflow also supports an [alternative backend](../exon_EN.md#independent-exonerate-backend) |
| SCO replay | Retain the Exon project and read stores. Sensitive also needs the paired libraries |
| Profile and ITS2 | Themisto on PATH |
| Population | minibwa, samtools, bcftools and PLINK 1.9. ADMIXTURE is optional |
| Alignment and phylogeny | [Stage-specific dependencies](../../manual/EN_US/command_line.md#12-runtime-dependencies) |

TipSeek itself runs without Python. The [examples](../../examples/README.md) use Bash. The optional helper build and distribution checks use Python.
