# MainFilter：reads 招募

[English](filter_EN.md) · [输出说明](../manual/ZH_CN/output.md) · [命令行指南](../manual/ZH_CN/command_line.md) · [快速入门](zh/index.md)

MainFilter 是 TipSeek 的通用 reads 招募层。它用参考序列中的 k-mer 扫描原始 reads，把命中 read（或完整 paired-end fragment）分配到相应 locus，供后续 `refilter` 和组装使用。它不是比对器，也不直接判定 contig 正确性、marker 丰度或群体结构。默认 UCE 不使用本页的两步路径，而使用融合的 `ucefilter`；见 [Assembler](assembler_ZH.md)。

## 在工作流中的位置

```text
FASTQ/FASTA + 每 locus 一个参考 FASTA
              ↓
          MainFilter
              ↓
      filtered_pe/（第一次、宽松招募）
              ↓
          refilter（去歧义、深度/大小限制）
              ↓
          filtered/ → assembler
```

在 `gene`、`exon` 与 `--legacy-uce-filter` 路径中，只要一对 reads 中任一 mate 命中，该 paired fragment 的两端都会保留。核心区命中可因此携带另一端的侧翼变异信息。默认 UCE 的 paired-fragment 规则由 `ucefilter` 在同一次扫描中执行。profiling 只使用首次招募，不运行 `refilter`。

## 可选的双端读段存储

Gene 和 Exon 模式默认使用 GM2。双端 FASTQ 样本可通过 `--read-storage tsr` 启用紧凑存储。样本调度和进程分配保持不变。

```bash
tipseek --assembly-mode gene --read-storage tsr -f samples.tsv -r refs -o run -p 4
tipseek export-fastq --sample run/1_Hx50 -o export/Hx50
```

第一条命令执行 Gene 全流程。第二条独立命令按需导出通过复筛的 FASTQ，样本目录名请替换为实际名称，导出目录需为空或尚未创建。也可分别运行 `filter`、`refilter` 和 `assemble`，各阶段沿用同一个 `--read-storage tsr` 选项。

- 每个样本的 `filtered_pe/reads.tsr` 保存双端序列、质量和家族内的分配顺序。`filtered/reads.keep` 保存每个家族的复筛决定。联动双端时每对一位，允许单端保留时每对两位。
- **组装和导出都需要这两个文件。** 保留样本目录名、参考家族集合和两个文件的相对位置。计划稍后导出时请勿使用 `--cleanup-intermediates`。切换格式或更换数据请使用新的输出目录。
- 复筛和组装只读取序列。导出时再解码质量值，按 GM2 的家族内编号还原 `read_N/1` 和 `read_N/2`。原始 FASTQ 名称和加号行不在保存范围内。
- 不提供存储选项时，Gene 和 Exon 仍使用 GM2 和复筛 FASTQ。没有位图时组装器沿用原 FASTA/FASTQ 入口。混放不同格式、位图损坏或来源不匹配会报错。
- [Exon 注释和 SCO 重建](exon_ZH.md)按样本识别 TSR 或成对的 GM2、FASTQ。它们使用首次招募的全部家族读段，无需复筛位图。Sensitive 还会读取原始文库。
- 直接使用组件时，`MainFilterNew` 采用 `-m 5 -subdir filtered_pe --read-storage tsr`。支持 `--tsr-quality zstd|lz4|raw` 和 `--tsr-share-min N`，默认 Zstd 1、门槛 9、共享区上限 12 MiB，门槛 0 关闭共享。`main_refilter_new` 加 `--write-keep` 生成位图，省略则直接输出 FASTQ。用 `-qd filtered_pe --export-keep filtered/reads.keep -o export` 导出。详见 [TSR 格式](development/tsr-v1.md)。

## 输入与参考

- 样本表是 tab 分隔的 `sample<TAB>R1<TAB>R2`；单端样本可省略 R2。每个非注释行必须恰为两列或三列，规范化后的样本名必须唯一，且列出的 reads 文件必须存在。
- 输入可为 FASTA、FASTQ 或 gzip 压缩 FASTQ；同一次运行的输入格式必须一致。
- `gene`、`exon` 和 `uce` 使用参考目录：每个 locus 一个 `.fa`/`.fasta`，文件主名就是 locus 名，不能重复。
- profiling 使用单个 marker FASTA 库，而不是 locus 目录。

`-kf` 是参考与 reads 共享的 k-mer 长度；`-s` 是 read 上的采样步长。每个 read 的末端窗口始终额外检查，避免尾端因步长被遗漏。含 N 或其他非 A/C/G/T/U 字符的窗口不会参与匹配。

## 匹配与分配语义

MainFilter 将一个 k-mer 与其反向互补统一为 canonical key，因此一次查询就能覆盖两条链；`-gr` 仅保留为兼容参数。一个 read 可以命中多个 locus，首次招募阶段会写入每个命中 locus；`refilter` 才负责进一步处理这种歧义。

使用只读映射字典且 `-s 4`、`-kf 16–32` 时，MainFilter 对不超过 256 bp 的读段每次滚动 4 个碱基，按原采样顺序批量查询索引。支持 AVX2 的 x86-64 处理器自动向量化编码，其他处理器使用标量编码。含歧义碱基的读段、长读段和其他步长继续逐碱基扫描，保留末端窗口和双端命中跨度规则。

在上述条件下，双端 FASTQ 使用 GM2 或 TSR 输出且未指定备用 k 时，每个进程按待查询的 k-mer 数量分批，每批最多八对读段。每对读段独立判定，按输入顺序写出。无法批量编码的读段对会单独处理。

`ref_reads_count_dict.txt` 表示“首次被招募到该 locus 的 reads 数”，不是最终组装覆盖度，也不是基因/等位基因拷贝数。

当 `-kf 21`、`-s 4` 且处理器支持 AVX-512 VBMI、BW 和 DQ 时，程序一次计算八个窗口的正向与反向互补序列，逐个取较小的键。双端批量查询直接写入置换后的键和位置。其他处理器仍使用 AVX2 或标量路径，v7 字典无需重建。

## 压缩输入

MainFilter、UCE 和 SCO Sensitive 整库招募共用 gzip 读取器。Linux 本机构建会检查 `/usr/include/isa-l/igzip_lib.h`。如果头文件在其他位置，请在构建前将 `TIPSEEK_ISAL_INCLUDE` 指向包含 `isa-l/` 的目录。运行时优先加载 `libisal.so.2`，不可用时按顺序探测 zlib-ng、系统 zlib。设置 `TIPSEEK_DISABLE_ISAL=1` 可关闭 ISA-L。启动日志会显示使用的解压后端。ISA-L 支持拼接的 gzip 成员，遇到截断或校验错误会终止读取。解压不会增加进程或线程。

开发者可用[独立的 PGO 构建流程](development/pgo.md)训练和评估指定程序。

## 缓存

同一套参考可通过 `--reuse-reference-cache` 复用字典。单样本 gene 和 exon 任务在过滤进程内准备字典，多样本任务先准备一份字典，再由各样本进程独立查询。`-p` 的含义不变。

当 `-kf` 为 16–32 时，MainFilter 以只读方式映射 v7 紧凑字典。操作系统可以在样本进程间共享文件页，单个进程的 RSS 也会计入这些共享页。请勿在运行中修改或截断字典。首次使用时会自动重建 v6 等旧格式字典。混用不同版本时，建议分开存放缓存，以免反复重建。加载时会核对参考名称与序列、k、链策略、格式和文件完整性。更长的 k-mer 继续使用原字典格式。

扫描步长不改变参考 k-mer 字典本身，只改变 reads 的探测位置。共享缓存目录应只由使用相同参考与 `-kf` 的任务共用。

<a id="mainfilter-index"></a>

### MainFilter 索引构建和分阶段统计

MainFilter 将置换后的 k-mer 分入 4,096 个分片。去掉分片编号已经表示的高位后，如果其余位和参考 ID 合计不超过 48 位，每条临时记录占 6 字节。各分片依次复用同一个排序缓冲区。更宽的记录仍使用原有的 64 位或 128 位表示。桶目录每 6 个桶一组生成，编码后的数据分块暂存，待记录和多重命中列表写完后顺序写出。v7 文件布局和查询规则保持不变。

在 `gene` 或 `exon` 命令中加上 `--workflow-profile` 可查看 `performance/mainfilter.tsv`。单独运行 `MainFilterNew` 时，设置 `TIPSEEK_MAINFILTER_PROFILE=1` 会将相同的分阶段指标写入标准错误流。默认关闭统计。

| 阶段 | 统计内容 |
|---|---|
| `collect` | 读取参考、计算参考标识、收集 k-mer 与参考 ID |
| `sort_dedup` | 分片内排序和去重 |
| `layout` | 统计多重命中列表长度并选择目录布局 |
| `encode_with_buckets` | 编码记录和多重命中列表，同时生成桶目录项 |
| `directory_write` | 写出目录、文件尾和完整性校验值 |
| `load` | 映射并验证新建索引 |
| `reuse_check_load` | 检查已有索引及参考输入，加载有效索引 |

Linux 和 macOS 的 `process_peak_so_far_kib` 表示进程启动至该阶段末的累计最高 RSS，单位为 KiB，可能来自此前阶段。其他平台显示 `NA`。索引统计不含读段过滤。如果旧索引失效，报告会同时出现复用检查和重新建库。

## Refilter 与可选计时

Gene 和 Exon 流程中，Refilter 在首次写出读段时同步累计保留的碱基数。深度和大小均未超限时，直接将文件移至 `filtered/`，移动失败时回退到复制。超限家族沿用原有的动态调 k 和抽样规则。默认 UCE 流程不经过此阶段。

k 不超过 64 时，Refilter 一次扫描同时构建正反链参考键。窗口长度不超过 11 时，每个键用两位记录命中方向。连续命中筛选通常使用比 `-kf` 更短的窗口。例如，Exon 的 `-kf 21` 对应 11 个碱基的初筛窗口。

运行前设置 `TIPSEEK_REFILTER_PROFILE=1`，标准错误流会输出以制表符分隔的 `refilter_profile` 记录，每行给出阶段名称和累计工作线程耗时（秒）。统计覆盖参考读取、初筛建表、读段解码、方向判断、临时写出、动态过滤、最终文件就位和仅复制模式。部分初始化与清理时间未计入，多线程计时可能重叠。正式比较耗时时建议关闭该选项。

## 输出与检查

- `ref_reads_count_dict.txt`：首次招募的逐 locus read 数。
- `filtered_pe/`：首次招募的读段。请保留到组装、导出及计划中的 SCO 重建全部完成。
- `filtered/`：复筛后的读段或 TSR 过滤位图。
- `filtered/large_files/` 暂存中间读段。单独调用 Refilter 时可用 `--keep-temporaries` 保留这些文件。

某个 locus 没有 reads 并不等于生物学上缺失。应同时检查参考距离、`-kf`、`-s`、测序深度和 `ref_reads_count_dict.txt`。若大量 locus 同时为零，优先检查参考目录、样本表路径和输入 reads 格式。

## Rust MainFilter 相比历史实现

历史 MainFilter 基线由上游维护，本 Rust-only 仓库不再包含其源码。Rust 版保持命令行语义、canonical 双链招募规则和输出格式不变；优化目标是减少每个 read 的 CPU、分配和 I/O 开销，而不是以更大 `-s` 换取速度。

| 部分 | 历史路径的主要成本 | Rust MainFilter 的做法 |
| --- | --- | --- |
| k-mer 扫描 | 解释器循环、对象/字符串处理 | 2-bit rolling k-mer；`k≤32` 用 `u64`，`33–64` 用 `u128`，更长 k-mer 才用字节键。 |
| 双链匹配 | 分别处理正反链 | canonical key，一次索引和一次查询覆盖正反链。 |
| 多 locus 命中 | 多个容器对象与间接访问 | 多命中 locus ID 压入连续 `packed_hits`，查询时直接取切片。 |
| 参考重复使用 | 每个样本重复构建/解析参考 | 带内容 SHA-256 校验的二进制字典缓存；失效时安全重建。 |
| FASTA/FASTQ 读取 | `String`、UTF-8 校验和大小写规范化拷贝 | 字节级 `read_until`，复用行/记录缓冲；DNA 查表同时接受大小写。 |
| gzip 输入 | 默认小缓冲导致较多 FFI/系统调用 | 使用 1 MiB 缓冲，按运行环境选择 ISA-L、zlib-ng 或系统 zlib。 |
| 分 locus 输出 | 频繁打开文件、全局 flush 抖动 | 常驻文件句柄、每 locus 缓冲、高/低水位批量 flush、有限 buffer pool 与大缓冲回收。 |
| 编码与日志 | 临时对象和频繁小写入 | 文本/GM2 编码复用 scratch buffer；日志使用缓冲写入。 |

实际收益取决于 reads、参考大小、k 和文件系统。在 DK40 UCE 的真实测试中，`k=33`、3,579 loci、1 Mi read pairs 的分 locus 输出从 18.35 s 降至 3.72 s，峰值内存从约 375 MiB 降至约 186 MiB；所有输出文件及 read-count 均逐字节一致。更详细的开发验证记录见[性能说明](development/mainfilter-performance.md)。

## 使用原则

1. 先用适合类群的参考与保守的 `-kf`/`-s` 完成准确性验证，再讨论速度。
2. 多样本运行时复用参考缓存；不要手动复制或混用不同参考生成的缓存文件。
3. 将 MainFilter 看作宽松招募，不将其计数直接解释为丰度或缺失。
4. 正式 gene/UCE 工作流使用正常筛选输出；内部仅扫描模式不产生可供组装的 reads，不是推荐分析路径。
