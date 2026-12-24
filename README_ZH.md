<p align="center">
  <img src="docs/images/tipseek_logo.png" alt="TipSeek logo" width="760">
</p>

# TipSeek

**从短读长测序数据中快速、低内存地恢复系统发育标记**

[![CI](https://github.com/GUIBA-EX/TipSeek/actions/workflows/ci.yml/badge.svg?branch=master)](https://github.com/GUIBA-EX/TipSeek/actions/workflows/ci.yml)
[![CodeQL](https://github.com/GUIBA-EX/TipSeek/actions/workflows/codeql.yml/badge.svg?branch=master)](https://github.com/GUIBA-EX/TipSeek/actions/workflows/codeql.yml)
[![Latest release](https://img.shields.io/github/v/release/GUIBA-EX/TipSeek?display_name=tag)](https://github.com/GUIBA-EX/TipSeek/releases/latest)
[![Rust: 1.100.1](https://img.shields.io/badge/Rust-1.100.1-orange)](Cargo.toml)
[![License: GPL-3.0-or-later](https://img.shields.io/badge/License-GPL--3.0--or--later-blue.svg)](LICENSE)

[English](README.md) · **中文** · [下载](https://github.com/GUIBA-EX/TipSeek/releases/latest) · [使用手册](manual/ZH_CN/command_line.md) · [更新记录](CHANGELOG.md) · [反馈问题](https://github.com/GUIBA-EX/TipSeek/issues)

TipSeek 可从浅层基因组测序（genome skimming）或靶向捕获数据中恢复超保守元件（UCE）及其侧翼序列、核基因和动物线粒体基因组。程序从 FASTQ 文件中招募与各个目标匹配的读段，再进行局部组装，无需先组装整个基因组。

## 选择工作流

运行 `cli/tipseek --help` 查看工作流，`cli/tipseek help exon` 查看常用参数，`cli/tipseek exon --help-all` 查看完整选项。v1.8.3 保留原有命令和阶段组合，详见[新旧命令对照](manual/ZH_CN/command_line.md#workflow-shortcuts)。

| 研究目的 | 命令或参数 | 主要输出 |
| --- | --- | --- |
| [恢复 UCE 及侧翼序列](docs/assembler_ZH.md) | `uce` | 组装序列、位点支持证据和样本汇总表 |
| [恢复核基因](docs/gene_ZH.md) | `gene`（默认） | 按样本和基因家族整理的候选序列 |
| [注释外显子与内含子](docs/exon_ZH.md) | `exon` | 编码序列、外显子边界和 GFF3 注释 |
| [重建单拷贝直系同源基因（SCO）](docs/exon_ZH.md#sco) | `sco` | 按参考坐标排列的序列及冲突记录 |
| [组装动物线粒体基因组](docs/mitochondria_CN.md) | `mito` | 环状或部分基因组及支持证据 |

![TipSeek 工作流及在 GeneMiner2 基因组装核心基础上扩展的功能](docs/assets/tipseek-vs-geneminer2-innovations.png)

## 安装

### Linux x86_64 预编译版

[v1.8.3 预编译包](https://github.com/GUIBA-EX/TipSeek/releases/tag/v1.8.3) 需要 glibc 2.39 或更高版本、libgcc 和 zlib。请保留 `cli/` 与 `optional/` 的相对位置。预编译包内含 ISA-L，设置 `TIPSEEK_DISABLE_ISAL=1` 可切换到 zlib-ng 或系统 zlib。MainFilter 自动选择处理器支持的指令集。

[miniprot Batch V5](docs/exon_ZH.md#可选的-miniprot-批处理) 在 Exon 精细比对中复用参考蛋白种子和同一候选区间的核酸种子。批次失败时，程序先尝试随包提供的 V4，仍失败则逐条调用 miniprot。候选排名、评分阈值和进程分配保持不变。

[MainFilter V4](docs/filter_ZH.md#mainfilter-index) 支持复用已有的 v7 参考索引。加上 `--workflow-profile` 可[查看索引各阶段耗时和内存用量](manual/ZH_CN/output.md#performance)。

```bash
curl -fLO https://github.com/GUIBA-EX/TipSeek/releases/download/v1.8.3/TipSeek-v1.8.3-linux-x86_64.tar.gz
tar -xzf TipSeek-v1.8.3-linux-x86_64.tar.gz
cd TipSeek-v1.8.3-linux-x86_64
cli/tipseek --version
```

### 从源码编译

安装 Git、C/C++ 编译器和 zlib 开发包，并通过 rustup 安装 Rust。工作区要求 Rust 1.100.1 或更新版本，默认固定使用 1.100.1。Linux 上可在构建前安装 ISA-L 开发包（Debian/Ubuntu 使用 `libisal-dev`），启用 gzip 加速。按下例编译已发布版本时，rustup 会使用对应标签指定的工具链。

```bash
git clone --branch v1.8.3 --depth 1 https://github.com/GUIBA-EX/TipSeek.git
cd TipSeek
cargo run --locked -p xtask -- build
cli/tipseek --version
```

使用 16 至 32 的 k 值时，[MainFilter V3](docs/filter_ZH.md#缓存) 会自动重建旧字典。交替使用不同版本时，建议分开存放缓存。

TipSeek 运行时无需 Python。部分工作流会调用外部工具，所需软件见[命令行指南](manual/ZH_CN/command_line.md)。

## 快速开始

在包含 `cli/` 的目录中运行以下命令。请将示例路径替换为实际路径。下面的命令为一个双端测序样本生成以制表符分隔的样本表，**不含表头**。

```bash
printf 'S1\t%s\t%s\n' "$PWD/reads/S1_R1.fq.gz" "$PWD/reads/S1_R2.fq.gz" > samples.tsv
```

每个样本占一行。UCE 提取要求 R1 和 R2 来自两个不同的文件。默认核基因流程也支持单端数据，此时省略第三列。参考目录中每个位点或基因家族各用一个 FASTA 文件。

### 1. 恢复 UCE 及侧翼序列

`uce` 等价于 `filter assemble --assembly-mode uce`，提取后停止。以下示例同时记录侧翼长度和资源占用。

```bash
cli/tipseek uce \
  -f samples.tsv -r uce_references -o uce_out -p auto \
  --flank-stats --workflow-profile
```

先查看 `uce_out/sample_summary.tsv` 中各样本的回收情况，再查看 `uce_out/uce_flanks.tsv` 中的侧翼长度。每个样本目录下的 `results/` 保存通过筛选的组装序列，`uce_assembly_summary.csv` 记录各位点的支持证据。

默认进行一轮读段补回。TipSeek 仅用样本读段延伸序列，不用探针序列填补缺口。若还要合并位点并建树，请把命令开头的 `cli/tipseek uce` 换成 `cli/tipseek --assembly-mode uce`，并去掉 `--flank-stats`。完整命令及所需软件见 [UCE 参数说明](manual/ZH_CN/command_line.md#73-组装与-uce)。

### 2. 恢复核基因

```bash
cli/tipseek gene -f samples.tsv -r family_references -o gene_out -p auto
```

在 `gene_out/gene/family_summary.tsv` 中查看各家族的候选序列统计。同一基因的多个片段可能分别成为候选序列，因此不能仅凭候选数判断拷贝数。

双端 FASTQ 样本可在 Gene 或 Exon 命令中添加 `--read-storage tsr`，将首次招募的读段和复筛决定保存在每个样本的两个文件中。默认仍使用 GM2。组装和[导出 FASTQ](docs/filter_ZH.md) 需要同时保留这两个文件。Exon 和 SCO 可直接读取首次招募的读段。

### 3. 注释外显子与内含子

Exon 模式已包含核基因恢复步骤。需要编码序列或 SCO 时，可以直接从这里开始。默认使用 **miniprot 0.18 或更高版本**，请确保可从 `PATH` 调用。也可安装 `exonerate-rs`，并在命令中加上 `--backend exonerate-rs`。

Gene 和 Exon 流程支持按需开启 [Refilter 计时](docs/filter_ZH.md#refilter-与可选计时)和[组装阶段计时](docs/gene_ZH.md#可选的组装阶段计时)。Linux x86_64 预编译包另附[可选的 miniprot 批处理组件](docs/exon_ZH.md)，需单独安装 miniprot 0.18-r281。

```bash
cli/tipseek exon \
  -f samples.tsv -r family_references -o exon_out -p auto
```

TipSeek 默认将编码区核酸参考翻译为蛋白质。若参考序列含有内含子，可用 `--proteins DIR` 提供对应的蛋白质 FASTA。注释结果位于 `exon_out/exon/`。如需重建 SCO，请保留 `exon_out/gene/`、`exon_out/exon/` 及各样本目录下的 `filtered_pe/`。

Linux 预编译包会自动启用 [miniprot Batch V5](docs/exon_ZH.md#可选的-miniprot-批处理)。请单独安装 miniprot 0.18-r281，并保留解压后的 `cli/` 和 `optional/` 目录结构。设置 `TIPSEEK_MINIPROT_BATCH=off` 可恢复逐条比对。

SCO 自动在同一家族的样本间共享参考坐标。要在不同命令之间[复用投影](docs/exon_ZH.md#复用参考蛋白投影)，请在运行前设置 `export TIPSEEK_PROJECTION_CACHE="$PWD/projection_cache"`。默认不写入持久缓存。

使用 [TSA 注释存储](docs/exon_ZH.md#可选的-tsa-注释存储) 时，在完整 Exon 命令中加入 `--annotation-storage tsa` 可按家族压缩 GFF3、原始比对和日志。默认仍写出独立文件。Standard 和 Sensitive 均可直接读取两种格式。设置 `TIPSEEK_EXON_PROFILE=1` 或 `TIPSEEK_SCO_PROFILE=1` 可查看[分阶段耗时](docs/exon_ZH.md#可选的注释与-sco-分阶段计时)。

### 4. 从 Exon 结果重建 SCO

默认的 **Standard** 模式复用已保存的比对结果和分配给各家族的读段。请在原 Exon 目录之外指定一个尚不存在的输出目录。

```bash
cli/tipseek sco --run exon_out -o sco_standard -p auto
```

**Sensitive** 模式还会核对其他参考蛋白，并扫描完整双端文库以补回缺失区域。文库表**必须含表头**。样本名要与 `exon_out/gene/samples/` 下的目录名完全一致，本例为 `1_S1`。读段路径可使用绝对路径，也可相对于文库表所在目录。

```bash
printf 'sample\tread1\tread2\n1_S1\treads/S1_R1.fq.gz\treads/S1_R2.fq.gz\n' > libraries.tsv
cli/tipseek sco --run exon_out -o sco_sensitive --sensitive \
  --panel family_references --library libraries.tsv -p auto
```

从 v1.7.9 起，Standard 和 Sensitive 自动启用 Read Rescue V2。严格恢复和自适应恢复共用六框翻译结果，分别判断冲突并统计读段支持。无需修改命令。

从 v1.7.8 起，若要使用相同文库和参考面板重复运行 Sensitive，可在首次运行前设置 `export TIPSEEK_LIBRARY_CACHE="$PWD/library_cache"`。默认关闭[整库招募缓存](docs/exon_ZH.md#可选的-sensitive-整库招募缓存)。请选择运行目录之外的私有目录。缓存包含样本序列，仍须保留原始读段。

若要比较两种模式对同一组目标的恢复效果，请在 Standard 命令中也加上 `--panel family_references`。两种模式都在新目录中写入 `sco/<家族>.fasta` 和 `manifest/sco_recovery.tsv`。缺失或无法裁决的碱基保留为 `N`。Sensitive 可能恢复更多序列，也可能增加不同注释后端之间的分歧。判断序列是否来自同一直系同源拷贝前，请复核 `sco_copy_qc/` 中的证据。详见 [SCO 指南](docs/exon_ZH.md#sco)。

### 5. 组装动物线粒体基因组

此流程适用于线粒体基因组通常为单条环状染色体的动物。请提供带注释的 GenBank 参考文件。

```bash
cli/tipseek mito -f samples.tsv -r mitochondrial_reference.gb -o mito_out
```

默认流程若无法确认稳定的环状结构，即使已组装出部分序列，也可能报错退出。请查看 `mito_out/<样本>/mito/mitochondrial_assembly_summary.tsv` 中的组装状态。

## 其他工作流

| 使用指南 | 命令 | 用途 |
| --- | --- | --- |
| [群体遗传分析](docs/population_ZH.md) | `population` | 构建群体参考序列、检测变异并进行主成分分析 |
| [标记分析](docs/profiling_ZH.md) | `profile` / `its2` | 评估标记支持度并恢复 ITS2 多拷贝序列。仅凭支持度不能鉴定物种 |
| [RAD 数据整合](docs/rad_CN.md) | `rad-probe` → `rad` → `rad-validate` | 将全基因组测序样本加入 RAD 矩阵，验证位点两侧的序列 |
| [重复序列分析](docs/te_ZH.md) | `te` | 无需参考基因组即可构建重复序列库并估计丰度 |

## 复现与续跑

- 记录 `cli/tipseek --version --verbose` 输出的版本信息，保留运行清单。若文件大小和修改时间均未变化，程序可能无法识别内容变动。
- 原生 `uce` 提取流程支持按样本续跑。在原命令后加上 `--resume`，保持样本表路径不变。可以在表尾追加新样本，请勿修改或重排原有行。
- 对支持清理的流程，使用 `--cleanup-intermediates --cleanup-dry-run` 预览待删除文件。先完成 SCO 重建，再清理家族读段。

详细说明见[命令行指南](manual/ZH_CN/command_line.md)、[输出文件说明](manual/ZH_CN/output.md)和[读段筛选指南](docs/filter_ZH.md)。

## 引用 TipSeek

请引用实际使用的版本。可通过 GitHub 的 **Cite this repository** 菜单获取[软件引用信息](CITATION.cff)。

> TipSeek contributors (2026). *TipSeek* (v1.8.3) [Software]. [GitHub](https://github.com/GUIBA-EX/TipSeek/releases/tag/v1.8.3).

## 致谢与许可

TipSeek 的参考引导基因组装模块源自 GeneMiner2。使用该模块时，请同时引用原始论文。

Yu XY, Tang ZZ, Zhang Z, Song YX, He H, Shi Y, Hou JQ, Yu Y. 2026. **GeneMiner2**: Accurate and automated recovery of genes from genome-skimming data. *Molecular Ecology Resources* 26:e70111. [doi:10.1111/1755-0998.70111](https://doi.org/10.1111/1755-0998.70111)

TipSeek 采用 [GPL-3.0-or-later](LICENSE) 许可。第三方代码来源与许可说明见 [NOTICE](NOTICE)。
