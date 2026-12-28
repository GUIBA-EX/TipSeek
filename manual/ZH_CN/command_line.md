# TipSeek 命令行指南

[English](../EN_US/command_line.md) · [项目总览](../../README_ZH.md) · [输出说明](output.md) · [工作流指南](../../docs/zh/index.md)

TipSeek 是 Rust 原生的参考引导 gene 与 UCE 恢复、exon/intron 注释、动物线粒体组装、RAD 补充、marker profiling、群体分析和保守 repeatome 分析工具。[三套可运行示例](../../examples/README.md#zh)附有合成读段和预期输出。[综合示意图](../../docs/assets/tipseek-vs-geneminer2-innovations.png)概括了相对于 GeneMiner2 衍生 gene-recovery 核心的扩展。

## 1. 从源码构建

### 1.1 构建依赖

完整构建需要：

- C/C++ 编译器和 [zlib](https://zlib.net/)；
- [Rust 和 Cargo](https://www.rust-lang.org/tools/install/)；

Rust/Cargo 是当前完整构建的必需依赖，用于编译主 reads 过滤器、二次过滤器、assembler、population 以及 alignment cleanup、sequence merge、reference trimming 和 UCE statistics 工具。

Ubuntu 可先安装系统依赖：

```bash
sudo apt install build-essential zlib1g zlib1g-dev
```

### 1.2 运行时依赖

系统发育流程按所选步骤调用部分外部程序：

```bash
conda install -c bioconda \
  aster blast clustalo fasttree iqtree mafft magicblast miniprot minimap2 raxml-ng trimal veryfasttree
```

可选工具：

- `--alignment-filter alifilter` 需要单独安装 AliFilter，并确保 `AliFilter` 位于 `PATH`。
- `population` 需要 `minibwa`、samtools、bcftools 和 PLINK 1.9。
- ADMIXTURE 用于遗传成分分析。若未安装，population 仍会完成公共参考、VCF、PLINK 面板和 PCA，并将状态记录为 `unavailable`。

population 外部程序默认从 `PATH` 查找，也可通过 `--population-minibwa`、`--population-samtools`、`--population-bcftools`、`--population-plink` 和 `--population-admixture` 分别指定。

### 1.3 下载与构建

```bash
git clone --depth 1 https://github.com/GUIBA-EX/TipSeek.git
cd TipSeek
cargo run --locked -p xtask -- build
```

构建后的统一入口为：

```bash
cli/tipseek -h
```

源码更新后应重新运行相同的 Cargo 命令。

## 2. 输入文件

多数 reads 恢复命令需要以下三个参数；`gene-resolve` 和 `gene-tree` 改用 `--gene-input` 与 `-o`，不需要 `-f/-r`：

- `-f FILE`：tab 分隔的样本表；
- `-r DIR`：参考序列目录；
- `-o DIR`：输出目录。

### 2.1 样本表

UCE 提取需要三个字段（样本名、R1、R2），R1 和 R2 必须是独立文件。两列样本表仍可用于支持单端输入的工作流。

```text
Sample_A	/data/reads/Sample_A_R1.fq.gz	/data/reads/Sample_A_R2.fq.gz
Sample_B	/data/reads/Sample_B_R1.fq.gz	/data/reads/Sample_B_R2.fq.gz
Sample_C	/data/reads/Sample_C_R1.fq.gz	/data/reads/Sample_C_R2.fq.gz
```

建议使用绝对路径。样本名应保持唯一；`population` 可在 R2 后追加可选的 `population` 与 `batch` 列，单端样本若填写元数据则应保留空 R2 列；population 会另行生成内部样本名和 VCF 样本名的对应表。

为每项分析使用独立目录。原生 `uce` 提取流程支持样本级 `--resume`。保持原命令和样本表路径不变，在末尾追加样本行，或在中断后重新执行原命令并加上 `--resume`。程序核对软件、参数、参考、原样本的行号和名称、reads 规范路径、大小、修改时间及已登记结果。不得删行或重排。已完成样本的结果损坏时拒绝复用，请另建目录运行。其他支持通用复用的流程仍要求整次成功。独立命令 mito、profiling、population、te、RAD、gene-resolve 和 gene-tree 不支持通用复用。群体分析请用 `--population-start-at`。

```bash
cli/tipseek uce -f samples.tsv -r references -o output -p auto \
  --memory 6G --workflow-profile --flank-stats
```

`--memory` 和 `--flank-stats`（原名 `--uce-flank-stats`）仅适用于原生 `uce` 提取流程，即 `filter assemble --assembly-mode uce`。内存预算接受整数 M、MiB、G 或 GiB，最低 256 MiB，默认自动检测。程序按可用内存和用户预算中较小者安排任务，每 GiB 允许一个并发任务，每 512 MiB 一个 CPU 单位，至少保留一个任务和一个 CPU 单位。过滤缓冲区合计最多使用预算的一半，单个上限 4096 MiB。调度器在任务完成时重新检查可用内存。索引、组装图和其他开销可能使总 RSS 超过预算。

`cli/tipseek --version [--verbose]` · `cli/tipseek filter --help` · `cli/tipseek assemble --help`

### 2.2 参考序列目录

每个 locus 使用一个 FASTA 文件，文件名即 locus 名；同一文件可包含一条或多条参考序列：

```text
references/
  uce-0001.fasta
  uce-0002.fasta
```

### 2.3 从已有 Exon 结果重建 SCO

**Standard** 是 `tipseek sco` 的默认模式，复用已有比对和家族双端读段。**Sensitive** 增加多参考蛋白校验，再扫描完整双端文库，适合缺失较多的样本。两种模式都不会重跑注释。

```bash
cli/tipseek sco --run exon_out -o sco_standard -p auto
cli/tipseek sco --run exon_out -o sco_sensitive --sensitive \
  --panel family_references --library libraries.tsv -p auto
```

从 v1.7.9 起，Standard 和 Sensitive 自动启用 Read Rescue V2。严格恢复和自适应恢复共用六框翻译结果，分别判断冲突并统计读段支持。无需修改命令。

从 v1.7.8 起，若要使用相同文库和参考面板重复运行 Sensitive，可在首次运行前设置 `export TIPSEEK_LIBRARY_CACHE="$PWD/library_cache"`。默认关闭[整库招募缓存](../../docs/exon_ZH.md#可选的-sensitive-整库招募缓存)。请选择运行目录之外的私有目录。缓存包含样本序列，仍须保留原始读段。用 `TIPSEEK_SCO_PROFILE=1` 查看按样本统计的缓存命中情况。用 `unset TIPSEEK_LIBRARY_CACHE` 关闭缓存。

请先保留 `exon_out/gene/`、`exon_out/exon/` 和各样本的 `filtered_pe/`，完成 SCO 重建再清理中间文件。输出目录须位于原分析目录之外且尚不存在。结果写入 `sco/<家族>.fasta`，缺失或无法裁决的位点保留 N。

Sensitive 使用带表头的制表符分隔文件。每个样本一行，第一列与 `exon_out/gene/samples/` 下的目录名完全一致。读段路径可以是绝对路径，也可以相对表格所在目录。示例中的 `1_Sample` 和文件名需按实际情况替换。

```bash
printf 'sample\tread1\tread2\n1_Sample\treads/R1.fq.gz\treads/R2.fq.gz\n' > libraries.tsv
```

Standard 可选用 `--panel`，Sensitive 必须提供。面板每个家族一个核酸 FASTA，包括没有候选序列的目标。对比两种模式时应使用同一面板和主参考。Sensitive 可能引入额外分歧，更多非 N 碱基不能单独证明直系同源关系。

`cli/tipseek sco --help` · [SCO](../../docs/exon_ZH.md#sco)

### 2.4 双端 FASTQ 紧凑存储

Gene 和 Exon 默认使用 `--read-storage gm2`。启用 [TSR](../../docs/filter_ZH.md) 时，在完整命令中加入 `--read-storage tsr`。若分步运行，请在初筛、复筛和组装时都传入该选项。切换格式时请使用新的输出目录。

```bash
cli/tipseek exon --read-storage tsr -f samples.tsv -r family_references -o exon_out -p auto
cli/tipseek export-fastq --sample exon_out/1_S1 -o exported_S1
```

第二条命令按需执行，样本目录名请替换为实际名称。导出使用 GM2 风格的家族内编号，需同时保留 `filtered_pe/reads.tsr` 和 `filtered/reads.keep`。SCO 自动识别存储格式，计划重建 SCO 时请勿使用 `--cleanup-intermediates`。Sensitive 还需原始双端文库。

完整 Exon 工作流可选用 [TSA](../../docs/exon_ZH.md) 压缩标准 GFF3 和原始比对。默认 `--annotation-storage files` 保留独立文件。SCO 自动识别两种格式。导出时用实际家族名替换 geneA，并指定运行目录外的新目录。

```bash
cli/tipseek exon --annotation-storage tsa -f samples.tsv -r family_references -o exon_tsa -p auto
cli/tipseek export-annotation --run exon_tsa --family geneA --type gff3 -o geneA_export
```

要跨命令复用参考蛋白投影，请在 Exon 和 SCO 运行前将 `TIPSEEK_PROJECTION_CACHE` 设为同一可信、可写的目录。该目录应位于运行目录和输出目录之外。默认不写入磁盘缓存。详见[投影缓存与命中率](../../docs/exon_ZH.md#复用参考蛋白投影)。

Linux 预编译包会自动启用 [miniprot Batch V5](../../docs/exon_ZH.md#可选的-miniprot-批处理)。请单独安装 miniprot 0.18-r281，并保留解压后的 `cli/` 和 `optional/` 目录结构。设置 `TIPSEEK_MINIPROT_BATCH=off` 可恢复逐条比对。批处理失败时优先尝试包内可用的 V4 回退组件，仍失败则逐条调用。用 `unset TIPSEEK_MINIPROT_BATCH` 恢复自动发现。

## 3. 子命令与默认流程

<a id="workflow-shortcuts"></a>

### 工作流简写

在 `gene`、`exon`、`uce` 或 `sco` 命令中加上 `--workflow-profile`，可[查看耗时、内存、磁盘和缓存统计](output.md#performance)。

对 Gene 和 Exon，[MainFilter V4](../../docs/filter_ZH.md#mainfilter-index) 会将建库或复用索引的统计写入 `performance/mainfilter.tsv`。若要跨输出目录复用字典，请在参考序列和 k-mer 长度相同的任务中使用 `--reuse-reference-cache --reference-cache-dir PATH`。

工作流名称放在第一个参数的位置。`tipseek --help` 列出所有入口。`tipseek help exon` 和 `tipseek exon -h` 显示常用参数。`tipseek exon --help-all` 列出该模块的高级参数和原名，`tipseek --help-all` 列出全局索引。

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

| 简写 | 等价的原命令 | 注意事项 |
| --- | --- | --- |
| `gene` | `--assembly-mode gene` | 与省略模式相同，输出家族候选序列。 |
| `exon` | `--assembly-mode exon` | 默认翻译核酸参考，可按家族提供蛋白参考。 |
| `uce` | `filter assemble --assembly-mode uce` | 提取后停止。如需继续合并和建树，请用不带阶段名的 `--assembly-mode uce`。 |
| `profile` | `profile` / `profiling` / `its2` | 使用 Themisto 统计标记支持度。 |
| `its2 --copy-mode host` | `profiling --profile-copy-mode host` | 必须指定 `host` 或 `symbiont`，并提供独立的 R1 和 R2 文件。 |
| `sco --sensitive` | `sco --mode sensitive` | 复用 Exon 结果。需要参考面板、双端文库 TSV 和新输出目录。默认仍为 Standard。 |

同一参数只写一次。例如，`exon --flank` 对应 `--gene-flank`，`mito --flank` 对应 `--mito-flank`。Exon 的 `--proteins`、`--backend`、`--backbone-id` 分别指定蛋白目录、注释后端和 SCO 参考序列 ID。`sco --backbone` 读取的是清单文件。CPU 预算默认仍为 `-p auto`，读段和注释存储默认仍为 `--read-storage gm2` 和 `--annotation-storage files`。

需要自定义阶段组合时沿用下方原命令。请勿在新增工作流名后追加阶段命令或 `--assembly-mode`。恢复已有任务时，请保持原参数顺序，并在支持续跑的流程中加上 `--resume`。

### 阶段命令与原有工作流

阶段子命令可按执行顺序列出；`mito`、`rad`、`population` 和 `te` 等独立流程会选择自己的固定计划：

| 子命令 | 功能 |
| --- | --- |
| `sco` | 从 Exon 缓存重建 SCO，使用独立输出目录 |
| `export-fastq` | 将 TSR 中通过复筛的读段按家族导出为 FASTQ |
| `filter` | 根据参考 k-mer 从原始数据招募 reads |
| `profile` / `profiling` / `its2` | 参考序列级 marker 支持；可选 ITS2 多拷贝恢复 |
| `refilter` | 进一步分配和过滤每个 locus 的 reads |
| `assemble` | 使用 wDBG 组装目标序列 |
| `gene-resolve` | 比对、建基因树并解析严格一对一子树 |
| `gene-tree` | 从 strict 或 multicopy gene trees 推断物种树 |
| `mito` | 恢复并验证常规单环动物线粒体基因组 |
| `rad-probe` / `rad` / `rad-validate` | 构建双 arm probe、恢复 WGS arm 并写出经验证的 RAD 矩阵 |
| `te` | 从短读长数据发现、整理、注释并定量保守 repeatome 单元 |
| `population` | 构建公共 UCE 参考并生成群体 SNP、PCA 和 ADMIXTURE 结果 |
| `consensus` | 在杂合位点生成一致性序列 |
| `trim` | 按参考序列裁切侧翼 |
| `combine` | 合并样本、比对、清理和过滤 alignment |
| `tree` | 构建溯祖树或串联树 |
| `stats` | 汇总 UCE 恢复统计并可选生成热图 |

不显式指定子命令时，由 `--assembly-mode` 选择一条完整恢复流程：

- `--assembly-mode gene`（默认）完成核基因家族候选的招募、refilter 与组装，并在 `<output>/gene/` 写出 cohort 汇总；
- `--assembly-mode exon` 先完成相同的候选恢复，默认从 coding 核酸 family bait 自动翻译参考蛋白，再由所选注释后端（默认 miniprot）在 `<output>/exon/` 写出经结构验证的结果；`--gene-protein-reference` 是可选的逐 family 覆盖，仅在 reading frame 无法可靠确定时需要；
- `--assembly-mode uce` 用于从 genome skimming 或 target capture 恢复 UCE，运行 `filter assemble combine tree`；融合 UCEFilter 已包含 refilter 语义，并跳过 `trim`，避免新恢复的 UCE 侧翼再次被裁回参考范围；
- `profiling` 先做一次招募，再由 Themisto 伪比对并输出参考序列级支持；默认不组装；`--profile-copy-mode host|symbiont` 启用 ITS2 恢复。不运行下游系统发育步骤。

默认 gene 模式示例：

```bash
cli/tipseek \
  -f /home/user/project/samples.tsv \
  -r /home/user/project/references \
  -o /home/user/project/output \
  -p 8
```

## 4. 恢复与 marker 分析流程

### 4.1 UCE

UCE 模式用于从 genome skimming 或 target capture reads 恢复 UCE core 及有 read 支持的 flank。默认融合 `ucefilter` 在一次扫描中完成招募、run-k 验证和逐 locus 自动选择，低深度 locus 原样通过，饱和 locus 才压缩冗余核心并保留 bait/contig 两端的 overhang 阶梯，直接写最终 per-locus FASTQ；完整 read pair 作为一个单位保留，不写 GM2 或候选 FASTQ。默认流程跳过 `trim`，避免新恢复的 flank 被裁回参考范围。

可选 `--uce-alignment-shadow` 只收集有界的内部比对证据，不改变自动 reads 选择；默认关闭。

下例还会合并位点并建树。仅需提取时请使用 `cli/tipseek uce -f samples.tsv -r references -o output -p 8`。

```bash
cli/tipseek --assembly-mode uce \
  -f samples.tsv -r references -o output -p 8
```

组装策略、后端选择、rescue、cache 和 QC 见[Assembler 章节](../../docs/assembler_ZH.md)。本手册只保留参数定义；输出字段见[输出文件说明](output.md)。

### 4.2 Marker profiling

Profiling 执行一次招募、Themisto 伪比对并输出参考序列级支持，默认不组装。它需要一个 `.fa` 或 `.fasta` marker 参考库；`--profile-group-map` 可选，仅增加 group 注释列。

```bash
cli/tipseek profile \
  -f samples.tsv -r marker_reference.fasta \
  -o output -p 8
```

使用 `profile` 或 `its2` 时可用 `--copy-mode host|symbiont`、`--group-map TSV` 和 `--decoy FASTA`。旧命令 `profiling` 仍使用带 `--profile-` 前缀的原参数。多拷贝恢复要求分别提供 R1/R2，保留未解决候选；共享索引用 `--reference-cache-dir`，并发样本数用 `-p`。Themisto 从 PATH 调用。旧版 profiling 阈值/k-mer、程序路径、专用缓存及强制重建参数会报错；沿用 k=21、阈值 0.8、有效 k-mer 比例 0.5、索引内存 2 GB 的默认值。迁移与结果解释见下方章节。

输入、decoy、cache、QC 与定量解释见[Profiling 章节](../../docs/profiling_ZH.md)。

### 4.3 Gene 家族恢复与解析

默认调用就是完整的 gene 候选恢复流程：每个 bait FASTA 为一个 family，可含多个物种。它输出候选而不直接宣称单拷贝。`--assembly-mode exon` 和 v1.8.0 的 `exon` 简写均在此基础上增加蛋白引导的结构注释。

```bash
cli/tipseek -f samples.tsv -r family_reference -o gene_output -p 8
cli/tipseek exon \
  -f samples.tsv -r family_reference -o exon_output -p 8
cli/tipseek gene-resolve --gene-input exon_output/exon -o gene_resolved -p 8
```

自动翻译、可选蛋白覆盖、模型 QC、经验证的补 N 与输出字段见 [exon 注释说明](../../docs/exon_ZH.md)。

`gene-resolve` 需要 MAFFT 与 IQ-TREE；可用 `--gene-taper correction_multi.jl` 做 masking。它先按不同样本数和 `--gene-min-aa-length`（默认 30 aa）做 pre-alignment QC，再以 `--gene-min-effective-codon-sites`（默认 30）和占有率做 post-alignment QC；详情见 `occupancy_qc.tsv`。`--gene-ufboot` 只能为 `0`（默认）或 `≥1000`。`family_qc.tsv` 是通过 post-alignment QC 的对齐统计，`tree_selection_qc.tsv` 记录 strict 子树和占有率。

```bash
cli/tipseek gene-tree --gene-input gene_resolved -o species_strict -p 8 \
  --gene-species-mode strict --gene-aster astral
cli/tipseek gene-tree --gene-input gene_resolved -o species_multi -p 8 \
  --gene-species-mode multicopy --gene-aster astral
```

strict 使用每树一条/样本的 ASTRAL 输入；multicopy 同时传入候选到样本的映射。两条路线均需要 ASTER2 `astral`。

### 4.4 TE / repeatome

`te` 是独立完整流程，不需要 `-r`。它使用四列样本表：`taxon_id sample_id read1 read2`（单端时省略第四列），并按 `discover → curate → annotate → quantify` 运行。

```bash
cli/tipseek te -f te_samples.tsv -o te_output -p 32
```

`--te-library` 可选地提供 `name#Class/Subclass` 格式的已分类 TE FASTA；注释不会合并 EQ 或替代完整 TE 注释。输出解释、阈值与重跑规则见 [TE / repeatome 章节](../../docs/te_ZH.md)。

### 4.5 动物线粒体

`mito` 是面向常规单环动物线粒体基因组的独立流程。它组合 bait 与已接受 contig seed，自适应提高 reads 预算，并且只有 overlap 或 unique read-graph bridge 加 junction reads 支持全部连接时才报告闭环。它不会用参考序列或 `N` 填补缺口。

```bash
cli/tipseek mito \
  -f samples.tsv -o mito_output \
  -r mitochondrial_reference.gb
```

适用范围、闭环判据、自适应停止和输出见[线粒体说明](../../docs/mitochondria_CN.md)。

### 4.6 RAD 补充

RAD 路线始终独立处理 R1 与 R2 限制性位点 arm。`rad` 不推断未测序的 insert；只有 `rad-validate` 会将两侧分别通过 breadth、identity 和 own-locus specificity 检查的样本提升到严格矩阵。

```bash
cli/tipseek rad-probe --ipyrad-loci assembly.loci -o rad_probe
cli/tipseek rad --rad-probe rad_probe/rad_reference \
  -f wgs_samples.tsv -o rad_out -p auto
cli/tipseek rad-validate --rad-probe rad_probe/rad_reference \
  --rad-recovery rad_out/rad_recovery -o rad_validate_out
```

probe 构建、fallback 招募、验证与解释见 [RAD 说明](../../docs/rad_CN.md)。

## 5. Population 群体遗传分析

### 5.1 适用范围与示例

`population` 拿多个已完成 UCE 组装的样本及其原始 reads，构建公共伪参考、联合 VCF、PCA 和 ADMIXTURE 输入。每个样本必须保留 `uce_assembly_summary.csv`、`results/` 中已接受的 contig，以及样本表所列 reads。

```bash
cli/tipseek population \
  -f /home/user/project/samples.tsv \
  -r /home/user/project/references -o output -p 8 \
  --assembly-mode uce --engine pseudoref \
  --population-admixture-k-min 2 --population-admixture-k-max 6
```

公共伪参考策略、分阶段重启、SNP 面板和必查 QC 见[Population 流程说明](../../docs/population_ZH.md)。个体缺失率、杂合度和成对 PI_HAT 写入 `population/structure/qc/`；大队列可用 `--skip-relatedness-qc` 跳过亲缘关系计算。仅在对应阶段产物已经通过校验时使用 `--population-start-at`。

## 6. 分步运行示例

只基于已有结果重建串联树：

```bash
cli/tipseek tree \
  -f samples.tsv -r references -o output \
  -m concatenation --phylo-program iqtree
```

生成 consensus，按参考裁切并合并：

```bash
cli/tipseek consensus trim combine \
  -f samples.tsv -r references -o output \
  -c 0.75 -ts consensus -tm all -tr 0.5 \
  -cs trimmed
```

从已有 UCE 结果生成统计表但不绘图：

```bash
cli/tipseek stats \
  -f samples.tsv -r references -o output \
  --stats-no-heatmap
```

## 7. 参数参考

以下列出主要公开参数及当前默认值。可用 `cli/tipseek --help-all` 查看完整参数索引。

### 7.1 通用输入与并行

| 参数 | 说明 |
| --- | --- |
| `-f FILE` | 样本表，必需 |
| `-r DIR` | 参考序列目录，必需 |
| `-o DIR` | 输出目录，必需 |
| `-p INT\|auto` | 共享 CPU 预算，默认 `auto`。自动模式统计 affinity/cpuset 允许的物理核心，并受 cgroup 或作业调度器上限约束；整数值可覆盖自动检测。 |

### 7.2 Reads 过滤与 re-filtering

| 参数 | 说明 |
| --- | --- |
| `-kf INT` | 过滤 k-mer 大小；UCE 模式默认 `23`，其他模式默认 `31` |
| `-s, --step-size INT` | reads 扫描步长，默认 `4` |
| `--max-reads INT` | 每个文件最多处理的 reads 数，单位为百万；`0` 表示不限 |
| `--reuse-reference-cache` | 复用经过校验的 filter 与 gene assembler 参考 k-mer cache |
| `--reference-cache-dir DIR` | reference cache 目录；默认 `output/.gm2_reference_cache`，且必须与上一参数同时使用 |
| `--depth-low-water-mark INT` | 低于该深度时尝试放宽条件招募更多 reads，默认 `50` |
| `--depth-limit INT` | re-filtering 处理的最高深度，默认 `768` |
| `--file-size-limit INT` | re-filtering 文件大小限制，默认 `6` |

### 7.3 组装与 UCE

| 参数 | 说明 |
| --- | --- |
| `-ka INT` | assembly k-mer 大小；默认 `0`，表示自动估算 |
| `--min-ka INT` / `--max-ka INT` | 自动估算范围，默认 `21` / `51` |
| `-e, --error-threshold INT` | k-mer 错误阈值，默认 `2` |
| `-sb, --soft-boundary VALUE` | 软边界：整数、`auto` 或 `unlimited`；默认 `auto` |
| `-i, --search-depth INT` | 搜索深度，默认 `4096` |
| `--min-coverage INT` | contig 最低 read depth，默认 `0` |
| `--assembler-implementation MODE` | `auto`（默认）、用于 `gene`/`exon` 的 `original-rust`，或用于 UCE 的 `uce-rust`；显式后端必须与所选模式一致 |
| `--assembler-read-chunk-size INT` | Rust assembler 每批读取的 reads 数，默认 `8192` |
| `--assembler-kmer-count-threads INT` | 每个 locus 的 k-mer 排序和计数线程；默认 `0`，表示自动分配 |
| `--assembler-graph-format MODE` | 可选组装图输出：`none`（默认）、`gfa`、`dot` 或 `both` |
| `--assembly-mode MODE` | `gene`、`exon` 或 `uce`；默认 `gene` |
| `--assembly-mode uce` | 默认使用 k=23/step=4、自动敏感招募、一轮受控 rescue，以及固定的 backbone/QC 安全设置 |
| `--uce-recruit-mode fast\|auto` | 招募策略；UCE 模式默认 `auto`，其他模式默认 `fast` |
| `--uce-rescue-reads` | 显式启用固定 k=21 的受控 rescue；为兼容旧命令而保留，UCE 模式已默认启用 |
| `--no-uce-rescue-reads` | 关闭 UCE 模式默认的 rescue 阶段 |
| `--uce-rescue-rounds 1\|2` | rescue 轮数；默认 `1` |
| `--uce-rescue-inverted-repeat-min-bp INT` | 若本轮 rescue 新引入至少该长度的精确倒置重复，则逐 locus 回退；默认 `150`，`0` 关闭 |
| `--uce-rescue-reverse-reuse-reference-scale FLOAT` | 实验性：缩放与任一组装臂已走路径互为反向互补节点的 reference bonus；范围 `0`--`1`，默认 `1.0`（关闭缩放），不改变 reads depth |

### 7.4 Exon 注释参数

| 参数 | 说明 |
| --- | --- |
| `--gene-protein-reference DIR` | 可选的逐 family `.faa` 覆盖；同名 stem 替换自动翻译，其余 family 仍自动推导 |
| `--gene-miniprot PATH` | miniprot 可执行文件；默认 `miniprot`，要求 0.18 或更高版本 |
| `--gene-exon-backend NAME` | exon 独立注释后端：`miniprot`（默认）或 `exonerate-rs`；Exonerate 从当前 PATH 调用，无需路径 |
| `--gene-exonerate-shadow` | 可选 exonerate-rs 对照，从当前环境 PATH 查找程序，无需路径；仅审计，不改变 miniprot 模型接纳；默认关闭 |
| `--gene-max-intron INT` | 传递给所选注释后端的最大 intron；默认 `50000` |
| `--gene-min-model-coverage FLOAT` | 常规 partial model 最低蛋白覆盖度；默认 `0.20`。仅补 N 尝试允许 1-aa 离散容差 |
| `--gene-complete-coverage FLOAT` | complete model 最低覆盖度；默认 `0.80`，并且仍要求到达蛋白两端 |
| `--gene-fragment-padding INT` | 仅为唯一互补片段重注释插入的 N 数；默认 `100`，`0` 关闭尝试 |
| `--gene-sco-reference ID` | 选择唯一匹配的参考记录作为 SCO 坐标骨架；默认按整个 cohort 自动选择 |
| `--gene-reads-root DIR` | 含逐样本配对招募 reads 的工作流根目录；默认使用当前工作流输出 |
| `--gene-flank INT` | `genes_flanked/` 两侧加入的实测碱基数；默认 `0`，不会加入 N |

候选只有在重注释得到唯一完整模型、全部人工区间位于 intron 且不接触 exon 时才离开 unresolved。详见 [exon 注释说明](../../docs/exon_ZH.md)。

### 7.5 Population

| 参数 | 说明 |
| --- | --- |
| `--engine MODE` | `pseudoref`（默认）、旧 `panref` 或 `panrefv2`；后两者使用 `-r` 指定的按locus bait目录 |
| `--population-panrefv2-include-low-confidence` | 将 `short` 或 `low_sample_support` PanRefV2 locus 也写入参考；默认仅保留 `pass` |
| `--population-reference-strategy MODE` | 仅 `pseudoref` 使用：`sqcl-longest`（默认）或 `supported` |
| `--population-reference-fasta FILE` | 使用固定外部 FASTA 作为公共参考；文件会复制到 `population/reference/`，不生成按样本的参考贡献统计 |
| `--population-min-mapq INT` / `--population-min-baseq INT` | 联合检测最低 MAPQ / base quality，默认 `20` / `20` |
| `--population-min-dp INT` / `--population-min-gq INT` | 低于阈值的基因型设为缺失，默认 `5` / `20` |
| `--population-min-qual FLOAT` | 最低位点 QUAL，默认 `20` |
| `--population-min-call-rate FLOAT` | 最低非缺失基因型比例，默认 `0.8` |
| `--population-min-mac INT` | 最低 minor allele count，默认 `2` |
| `--population-ld-window INT` / `--population-ld-step INT` | LD pruning 窗口和步长，默认 `50` / `5` SNP |
| `--population-ld-r2 FLOAT` | LD pruning 的 r² 阈值，默认 `0.2` |
| `--population-admixture-k-min INT` / `--population-admixture-k-max INT` | ADMIXTURE K 范围，默认 `2` / `6`；最大 K 不超过样本数 |
| `--population-admixture-cv INT` | ADMIXTURE CV 折数，默认 `10`，不超过样本数 |
| `--population-start-at STAGE` | 从 `reference`（默认）、`mapping`、`calling` 或 `selection` 开始；后 3 者分别复用已检查的参考、BAM 或过滤 VCF |
| `--population-stop-after STAGE` | 在 `reference`、`mapping`、`calling` 或 `selection` 后停止；默认 `selection` |
| `--population-skip-mark-duplicates` | 跳过 samtools duplicate marking |
| `--population-skip-plink` | 不生成 PLINK、PCA、LD-pruned 或 ADMIXTURE 结果 |
| `--population-skip-admixture` | 生成 PLINK 和 PCA，但不运行 ADMIXTURE |
| `--population-minibwa PATH` | minibwa 可执行文件，默认 `minibwa` |
| `--population-samtools PATH` | samtools 可执行文件，默认 `samtools` |
| `--population-bcftools PATH` | bcftools 可执行文件，默认 `bcftools` |
| `--population-plink PATH` | PLINK 1.9 可执行文件，默认 `plink` |
| `--population-admixture PATH` | ADMIXTURE 可执行文件，默认 `admixture` |

阶段恢复通过完成记录拒绝过期或缺少校验记录的旧输出。修改基因型/位点过滤阈值时从 `calling` 开始，可复用原始联合检测结果；仅修改面板参数时从 `selection` 开始。参考输入改变时需从 `reference` 重跑。身份校验和资源预算见 [Population 指南](../../docs/population_ZH.md)。

### 7.6 Consensus、裁切与合并

| 参数 | 说明 |
| --- | --- |
| `-c, --consensus-threshold FLOAT` | consensus 阈值，默认 `0.75` |
| `-ts, --trim-source SOURCE` | `assembly` 或 `consensus`；默认使用上一步结果 |
| `-tm, --trim-mode MODE` | `all`、`longest`、`terminal` 或 `isoform`；默认 `terminal` |
| `-tr, --trim-retention FLOAT` | 参考裁切的保留长度比例，默认 `0` |
| `-cs, --combine-source SOURCE` | `assembly`、`consensus` 或 `trimmed`；默认使用上一步结果 |
| `-cd, --clean-difference FLOAT` | alignment 最大可接受成对差异，默认 `1.0` |
| `-cn, --clean-sequences INT` | alignment 最少序列数，默认 `0` |
| `--msa-program PROGRAM` | `clustalo` 或 `mafft`；默认 `mafft` |
| `--msa-threads INT` | 每个 MSA 任务的线程数，默认 `1`，且不能大于 `-p` |
| `--alignment-filter PROGRAM` | `trimal`、`alifilter` 或 `none`；默认 `trimal` |
| `--filter-processes INT` | 并行 alignment-filter 任务上限，默认等于 `-p` |
| `--alifilter-model MODEL` | AliFilter 模型名或 `model.json` 路径 |
| `--strict-combine-errors` | 任一 locus 的 alignment、清理或过滤失败时立即停止 |
| `--no-alignment` | 跳过多序列比对 |
| `--no-trimal` | 已弃用；等同于 `--alignment-filter none` |

### 7.7 建树与统计

| 参数 | 说明 |
| --- | --- |
| `-m, --tree-method METHOD` | `coalescent` 或 `concatenation`；默认 `coalescent` |
| `-b, --bootstrap INT` | bootstrap 次数，默认 `1000` |
| `--phylo-program PROGRAM` | `raxmlng`、`iqtree`、`fasttree` 或 `veryfasttree`；默认 `fasttree` |
| `--stats-no-heatmap` | 不生成 UCE 统计热图 |
| `--stats-count-input-reads` | 统计输入 FASTQ reads 以填写 `InputReads` 和 `PctFiltered`；大数据集上较慢 |

比例类参数使用 `0–1` 小数。对正式数据修改过滤阈值前，建议先保留默认值完成小规模测试，并同时检查中间 VCF、mapping QC 和 locus 占有率。

exon 注释自动使用当前输出下的配对招募 reads 做保守连接审计；`--gene-reads-root DIR` 可指定原工作流根目录。`-p` 控制 GeneMiner2 式 SCO 任务池并行（最多 64）；每个 SCO 完成后立即领取下一项，每次比对单线程，队列收尾时剩余 SCO 可借用空闲核，总预算仍为 `-p`。详见 [exon 模式](../../docs/exon_ZH.md)。

`--gene-sco-reference ID`：固定每个 SCO 内用于恢复序列坐标的参考记录。`exon/sco/<SCO>.fasta` 每样本一条汇总序列，缺失和冲突用 N；不等于完整 CDS 或经验证的单拷贝。
