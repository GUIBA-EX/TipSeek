<p align="center">
  <img src="docs/images/tipseek_logo.png" alt="TipSeek logo" width="760">
</p>

# TipSeek

**从短读长测序数据中快速、低内存地恢复系统发育标记**

[![CI](https://github.com/GUIBA-EX/TipSeek/actions/workflows/ci.yml/badge.svg?branch=master)](https://github.com/GUIBA-EX/TipSeek/actions/workflows/ci.yml)
[![CodeQL](https://github.com/GUIBA-EX/TipSeek/actions/workflows/codeql.yml/badge.svg?branch=master)](https://github.com/GUIBA-EX/TipSeek/actions/workflows/codeql.yml)
[![Latest release](https://img.shields.io/github/v/release/GUIBA-EX/TipSeek?display_name=tag)](https://github.com/GUIBA-EX/TipSeek/releases/latest)
[![Rust: 1.100.1](https://img.shields.io/badge/Rust-1.100.1-orange)](rust-toolchain.toml)
[![License: GPL-3.0-or-later](https://img.shields.io/badge/License-GPL--3.0--or--later-blue.svg)](LICENSE)

[English](README.md) · **中文** · [下载](https://github.com/GUIBA-EX/TipSeek/releases/latest) · [使用手册](docs/zh/index.md) · [更新记录](CHANGELOG.md) · [反馈问题](https://github.com/GUIBA-EX/TipSeek/issues)

TipSeek 可从浅层基因组测序（genome skimming）或靶向捕获数据中恢复超保守元件（UCE）及其侧翼序列、核基因和动物线粒体基因组。程序从 FASTQ 文件中招募与各个目标匹配的读段，再进行局部组装，无需先组装整个基因组。

## 安装

[下载 v1.8.5 Linux x86_64 预编译包](https://github.com/GUIBA-EX/TipSeek/releases/download/v1.8.5/TipSeek-v1.8.5-linux-x86_64.tar.gz)，解压后保留 `cli/` 和 `optional/` 的相对位置。运行环境需要 glibc 2.39 或以上版本、libgcc 和 zlib。运行 `cli/tipseek --version` 检查安装。

从源码构建时，先安装 [rustup](https://rustup.rs/)、C/C++ 编译器和 zlib 开发文件，再在仓库根目录运行以下命令。详见[安装与依赖](docs/zh/installation.md)。

```bash
cargo run --locked -p xtask -- build
cli/tipseek --version
```

## 快速开始

在包含 `cli/` 和 `examples/` 的目录中任选一条命令。每套[示例](examples/README.md#zh)都使用随附的合成数据，在独立目录生成结果并逐字节核对。前两套只需 TipSeek 和常用命令行工具，第三套还需 miniprot 0.18-r281。

```bash
bash examples/01_UCE/run.sh
bash examples/02_Gene/run.sh
bash examples/03_Exon_SCO/run.sh
```

使用自己的双端数据时，将每个 UCE 靶标放入 `probes/` 下单独的 FASTA 文件。样本表以制表符分隔，不加表头。

```bash
printf 'S1\t%s\t%s\n' "$PWD/reads/S1_R1.fq.gz" "$PWD/reads/S1_R2.fq.gz" > samples.tsv
cli/tipseek uce -f samples.tsv -r probes -o uce_out -p auto --flank-stats
```

先查看 `uce_out/sample_summary.tsv` 中各样本的回收率，再查看 `uce_out/uce_flanks.tsv` 中每个靶标的左右侧翼长度。[UCE 教程](docs/zh/workflows/uce.md)

从已有结果生成[离线 HTML 报告](docs/zh/report.md)。可查看多样品热图、筛选 SCO 家族并导出矩阵，无需重跑分析。

```bash
cli/tipseek report -i uce_out -o uce.html
```

## 选择工作流

| 目标 | 命令 |
|---|---|
| [UCE 及侧翼](docs/zh/workflows/uce.md) | `uce` |
| [核基因候选](docs/zh/workflows/gene.md) | `gene`（默认） |
| [外显子与内含子](docs/zh/workflows/exon.md) | `exon` |
| [单拷贝直系同源基因](docs/zh/workflows/sco.md) | `sco` |
| [动物线粒体基因组](docs/zh/workflows/mito.md) | `mito` |
| [标记分析](docs/zh/workflows/profile.md)及 [ITS2 拷贝](docs/zh/workflows/its2.md) | `profile`、`its2` |
| [群体遗传](docs/zh/workflows/population.md) | `population` |
| [RAD 矩阵补充](docs/zh/workflows/rad.md) | `rad-probe`、`rad`、`rad-validate` |
| [重复序列](docs/zh/workflows/te.md) | `te` |

![TipSeek 工作流及在 GeneMiner2 基因组装核心基础上扩展的功能](docs/assets/tipseek-vs-geneminer2-innovations.png)

## 使用手册与引用

`cli/tipseek --help` 列出工作流。用 `cli/tipseek exon --help-all` 查看某一模块的全部选项。

[工作流指南](docs/zh/index.md) · [参数与兼容命令](manual/ZH_CN/command_line.md) · [输出文件](manual/ZH_CN/output.md) · [常见问题](docs/zh/troubleshooting.md)

运行 `cli/tipseek --version --verbose` 记录版本与提交号。请引用实际使用版本的 [TipSeek 软件](CITATION.cff)。

## 致谢与许可

TipSeek 的参考引导基因组装模块源自 GeneMiner2。使用该模块时，请同时引用原始论文。

Yu XY, Tang ZZ, Zhang Z, Song YX, He H, Shi Y, Hou JQ, Yu Y. 2026. **GeneMiner2**: Accurate and automated recovery of genes from genome-skimming data. *Molecular Ecology Resources* 26:e70111. [doi:10.1111/1755-0998.70111](https://doi.org/10.1111/1755-0998.70111)

TipSeek 采用 [GPL-3.0-or-later](LICENSE) 许可。第三方代码来源与许可说明见 [NOTICE](NOTICE)。
