# Exon/intron 注释

[English](exon_EN.md) · [Gene 工作流](gene_ZH.md) · [命令行指南](../manual/ZH_CN/command_line.md) · [快速入门](zh/workflows/exon.md) · [SCO](zh/workflows/sco.md)

`--assembly-mode exon` 在默认 gene family 恢复流程之后增加蛋白引导的 exon/intron 注释。默认直接从 coding 核酸 bait 推导蛋白参考，不要求另备 `.faa`；外部蛋白可作为可选覆盖。该模式不用于 UCE。

## 输入与命令

`-r` 目录中每个 `.fa`、`.fas` 或 `.fasta` 文件定义一个 family，可包含多个物种的 CDS、拼接 exon 或其他保持 coding frame 的核酸 bait。

```text
family_reference/
├── geneA.fasta
└── geneB.fa
```

默认流程使用标准核遗传密码表自动翻译这些核酸参考。若 bait 包含 intron、属于非编码序列、使用非标准遗传密码或不能解释为 coding sequence，应提供外部蛋白目录；文件必须以同名 family stem 加 `.faa` 命名。目录可以不完整：有 `.faa` 的 family 使用外部蛋白，其余 family 仍自动翻译。

`tipseek exon` 与 `tipseek --assembly-mode exon` 运行相同的完整流程。无需追加 `filter` 或 `assemble`。用 `tipseek exon --help-all` 查看高级参数和原名。

```bash
cli/tipseek exon \
  -f samples.tsv \
  -r family_reference \
  -o exon_output \
  -p 8
```

可选的外部蛋白覆盖为：

```bash
cli/tipseek exon \
  -f samples.tsv -r family_reference \
  --proteins family_proteins \
  -o exon_output -p 8
```

默认注释后端要求 miniprot 0.18 或更高版本；也可指定 `--backend exonerate-rs`，从当前环境 PATH 调用 `exonerate-rs`，此时不需要 miniprot。TipSeek 先将恢复候选写入 `exon_output/gene/`，再将结构结果写入 `exon_output/exon/`。

从 v1.7.1 起，Exon 与 Gene 共用优化后的参考组装器，无需修改命令。可用[组装阶段计时](gene_ZH.md#可选的组装阶段计时)单独查看组装耗时。计时不包含后续的蛋白引导注释。

## 可选的 TSA 注释存储

在完整 Exon 命令中加入 `--annotation-storage tsa`，可将标准 GFF3、原始比对及后端日志按样本和家族压缩到 `exon/annotation_store/`。默认的 `--annotation-storage files` 仍写出原目录。两种方式都保留独立的模型表、坐标表、CDS 和蛋白文件。读段存储和进程分配不受影响。

Standard 和 Sensitive 自动读取原目录或 TSA，无需先导出。请保留运行目录中的归档、`exon/manifest/replay.tsv`、Gene 结果和读段证据。不要混放两种格式。遇到缺失或损坏的归档时程序会报错。单条记录含路径超过 256 MiB 时请用 files 模式重跑。

```bash
cli/tipseek export-annotation --run exon_output -o geneA_gff \
  --sample 1_sample --family geneA --type gff3
cli/tipseek export-annotation --run exon_output -o raw_export --type raw
cli/tipseek export-annotation --run exon_output -o full_export
```

将示例中的样本目录名和家族名替换为实际值。目标须为运行目录外的新目录。可使用完整运行目录或独立注释目录作为输入。省略筛选条件时导出全部标准 GFF3 和原始后端文件，包括日志。完整导出会重新创建大量小文件。

## 复用参考蛋白投影

同一家族内，SCO 自动在样本间共享骨架和有序参考蛋白序列均相同的投影。若要跨命令复用，请在运行目录和输出目录之外指定可信、可写的缓存目录。默认不写入持久缓存。

```bash
export TIPSEEK_PROJECTION_CACHE="$PWD/projection_cache"
TIPSEEK_EXON_PROFILE=1 cli/tipseek exon -f samples.tsv -r family_reference -o exon_output -p 16
TIPSEEK_SCO_PROFILE=1 cli/tipseek sco --run exon_output -o sco_standard -p 16
```

缓存只保存参考序列及其比对结果。参考序列、骨架或缓存格式版本变化时重新计算。文件损坏或读取失败时自动重算。两次运行之间可删除缓存目录。桥接验证、多序列比对检查和读段支持仍按样本独立判断。

启用分阶段计时后，额外的 `EXON_PROJECTION_CACHE` 或 `SCO_PROJECTION_CACHE` 行分别记录内存命中、磁盘命中、未命中和读写或校验错误次数。命中率为 `(memory + disk) / (memory + disk + misses)`，只统计需要比对的非空、非相同序列对。辅助参考序列也参与投影，计数可能高于最终投影表的行数。

## 可选的注释与 SCO 分阶段计时

```bash
TIPSEEK_EXON_PROFILE=1 cli/tipseek exon -f samples.tsv -r family_reference -o exon_output -p 16
TIPSEEK_SCO_PROFILE=1 cli/tipseek sco --run exon_output -o sco_standard -p 16
```

计时默认关闭。将对应变量设为 `1` 后，程序在标准错误流输出制表符分隔的三列，依次为 `EXON_PROFILE` 或 `SCO_PROFILE`、阶段名和秒数。Sensitive 使用同一个 SCO 开关。

- `wall.total` 是注释或重建组件的实际耗时，排除上游读段过滤和组装。多家族并行注释分别记录任务准备、并行注释、结果合并（`wall.merge`）、临时文件清理和重放清单生成。
- SCO 分别记录缓存校验、候选和参考加载、Sensitive 整库扫描、重建及结果汇总。仅显示执行过的阶段。
- `worker.*` 是各家族内操作的累计耗时，包含等待子进程和文件读写的时间。并行运行时可能超过实际耗时，不能与 `wall.*` 相加。

独立家族的 GFF3 和原始比对目录会整体移动。同名目录沿用逐文件冲突检查。共享表格按原样本和家族顺序合并。SCO 流式核对缓存路径、大小和修改时间，兼容 v1.7.3 生成的清单。

## 可选的 miniprot 批处理

### Linux 预编译包

请单独安装 miniprot 0.18-r281。Linux 预编译包默认使用 `optional/tipseek-miniprot-batch`（V5），并提供 `optional/tipseek-miniprot-batch-v4` 用于回退。请保留 `cli/` 与 `optional/` 的相对位置。已有的 V2、V3 和 V4 组件仍可使用。

### 从源码构建

在已装有 miniprot 0.18-r281、Python 3.12+、Make、GCC 和 zlib 开发文件的 Linux x86-64 上，从仓库根目录构建并验证批处理组件。将示例路径换成本机的 miniprot 路径。

```bash
cargo run --locked -p xtask -- build
python3 scripts/miniprot_batch/build.py
python3 scripts/miniprot_batch/check.py --miniprot /path/to/miniprot
export TIPSEEK_MINIPROT_BATCH="$PWD/target/release/tipseek-miniprot-batch"
```

运行上文的 Exon 命令时使用 `cli/tipseek`，并用 `--gene-miniprot` 指定同一个 miniprot。构建脚本下载并核验固定的 v0.18 源码包，也可用 `--archive /path/to/v0.18.tar.gz` 离线构建。分发组件时保留随附的 `LICENSE.miniprot`。

当前源码默认构建 Batch V5。每个家族先做蛋白预筛选，再按原始顺序将通过的候选送入助手。V5、V4 和 V3 每批最多 128 条，V2 和显式指定的 V1 每批最多 64 条。不同家族的候选不会混入同一批。每个候选仍独立比对、排名和编号。稀疏匹配时，助手用倒排索引定位共享种子的蛋白，保留原始种子的全部位置和重复次数。程序核验整批响应后，按原始候选顺序写出结果，包括未通过筛选的记录。

V5 在同一批内复用已排序的蛋白种子，仅在同一候选、同一链和完全相同的区间内复用核酸种子。相同种子的所有位置按组配对后交回 miniprot 排序。切换候选时立即清空区间缓存。

如需安装两种组件，运行以下命令。GCC 可选参数为 `--lto`、`--native`（仅限本机）和 `--pgo-training-dir DIR`。PGO 训练目录中需包含同名配对的目标 `.fa` 和蛋白 `.faa`。默认构建不使用这些参数。

```bash
python3 scripts/miniprot_batch/build.py --output optional/tipseek-miniprot-batch
python3 scripts/miniprot_batch/build.py --v4 --output optional/tipseek-miniprot-batch-v4
unset TIPSEEK_MINIPROT_BATCH
```

家族队列和 `-p` 的含义不变。家族工作线程直接读取原始候选和参考文件，共享按样本解析的组装标记。请在运行期间保持输入不变。补 N 复注释和影子验证仍逐条调用。自动发现时，若主组件缺失、版本不兼容或 V5 批次失败，程序会尝试同包内通过版本核验的 V4。所有可用组件均失败时，整批改为逐条调用。显式指定路径时不尝试同包内的其他组件。命令记录和 stderr 可能不同。

设置 `TIPSEEK_EXON_PROFILE=1` 可查看 `EXON_COUNT` 和 `EXON_PROFILE`。前者记录候选数、通过数、批次调用数、回退候选数等。后者的 `wall.*` 为阶段墙钟时间，`worker.*` 和 `helper.*` 为累计秒数。筛选计时包含翻译和匹配，助手的运行时间包含在等待时间内，不能直接相加。V4 和 V5 提供内部计时。V5 将 `helper.map` 细分为 `helper.anchors`、`helper.chaining`、`helper.refinement`（含重新链化）和 `helper.dp_extension`（含最终排序）。`refine_protein_*` 和 `refine_interval_*` 分别统计蛋白和区间缓存的命中与未命中次数。`v4_retry_targets` 和 `fallback_targets` 分别统计转交 V4 和逐条重试的候选数。

如需固定使用 V4，在预编译包根目录运行 `export TIPSEEK_MINIPROT_BATCH="$PWD/optional/tipseek-miniprot-batch-v4"`。运行 `export TIPSEEK_MINIPROT_BATCH=off` 可禁用批处理。显式路径也可指定 V1 文件模式组件。路径无效时逐条调用 miniprot。用 `unset TIPSEEK_MINIPROT_BATCH` 恢复自动发现。

## 实现方法

1. 默认 gene 工作流完成 reads 招募、refilter、组装及跨样本候选汇总。
2. 未提供同名 `.faa` 时，TipSeek 平等检查正反两条链的六个 reading frame。允许并移除正常末端终止；任何含内部终止的 frame 都直接排除，不修补也不屏蔽后继续使用。
3. 只有一种无内部终止 frame，或某个 frame 从起始甲硫氨酸和/或末端终止获得唯一最强的 CDS 端点支持时，才直接接受该序列；其中最长的可信翻译作为 family anchor。其余歧义序列只有在某个 frame 对该 anchor 获得唯一且大于零的氨基酸 3-mer Dice 相似度时才接受。没有可信 anchor、最佳结果并列或完全不相似时，不为该序列输出蛋白，并记录 `ambiguous_reading_frame`；若该 family 没有其他可用参考，则需要提供同名 `.faa`。所有候选和最终选择写入 `manifest/reference_translation.tsv`。
4. 对每条候选 contig 独立运行所选注释后端，避免一条 partial candidate 通过 target competition 压制另一条互补 candidate。
5. miniprot 后端从嵌入 PAF 读取比对证据，从 GFF3 读取 exon/CDS 坐标、方向和 phase；exonerate-rs 后端从 vulgar 操作和实测候选 DNA 重建模型字段。两种后端共用结构质控。
6. 重叠模型按结构缺陷、蛋白覆盖度、alignment score、identity、剪接证据与后端模型 rank 确定性竞争；不重叠模型保持独立。
7. 对选中模型分类，写入结构化审计表，并分别进入 resolve-eligible 或 unresolved 输出。

基因组输出保留 `N` 与其他 IUPAC 碱基，因此所有坐标始终对应实际用于注释的候选序列。

## 模型接纳条件

只有已选中的 `complete`、`terminal_partial` 与 `internal_partial` 模型可以进入 `cds/` 和后续 `gene-resolve`。合格模型必须满足：

- 无 frameshift 或内部终止；
- CDS phase 明确且连续；
- CDS 长度为 3 的倍数；
- 翻译结果不含 `X`；
- 不含未识别的非经典剪接；
- 不存在未解决的模型竞争。

注释 CDS 保留一个正常末端终止密码子；仅在准备蛋白与密码子比对时，才将它与对应末端 `*` 一并移除。其他状态，包括 `low_coverage`、`frameshifted`、`internal_stop`、`phase_inconsistent`、`ambiguous_cds` 和 `ambiguous_model`，保留在 `unresolved/` 与 manifest 中。

## 短外显子与多 contig 恢复

exon 模式会继续搜索剩余参考种子，并从已有 reads 的高支持图节点恢复无参考种子的非分叉片段，保留至少 30 nt 的候选；普通 gene 模式保留原有搜索和长度门槛。miniprot 采用 `-L 10 -n 2 --outc 0` 保留短命中，低覆盖片段不会因此自动进入 resolve。

片段先在同一蛋白参考下比较，再按参考坐标构建有向无环图。参与串联的片段至少覆盖 10 aa、identity ≥80%，且无移码、内部终止、未知编码碱基、内部 query 缺口或剪接缺陷。可组合两个及以上 contig，包括位于蛋白中间的短片段；同一 contig 不能重复进入一条链。相邻片段 identity 差不超过 15 个百分点；重叠 CDS 必须按参考坐标逐碱基一致才可去重，不再使用固定的 12 aa 重叠上限；含插入/缺失、无法对应编码坐标的重叠不裁剪。

存在覆盖接近的替代链时标记 `ambiguous`。每个参考最多 128 个节点、每个末端最多 64 条路径；搜索被截断时标记 `search_limit`，不据此自动接纳。跨不同参考物种、但 contig 顺序和方向相同的链会合并记录。这些限制控制组合规模，也意味着复杂重复区域可能仍未解决。

两种输出分别表达不同证据：

- `fragment_cds/`：按参考排序的 CDS 串联假设，标记 `reference_ordered_unvalidated`，不会自动进入 resolve。内部缺失编码区按缺失 aa × 3 补 N；这些 N 不代表内含子。无法可靠按 query 坐标切割的片段不导出该假设。
- `supercontigs/` 与正常 `cds/`：对唯一、覆盖足够且到达参考两端的链，在每两个已定向来源 contig 之间插入 `--gene-fragment-padding` 个 N（默认 100），调用所选后端重新注释。只有唯一完整、结构可靠的正向模型可以接纳；每段 N 都必须位于内含子内、不能与 exon 重叠，且每个来源片段必须保留编码支持，不能跳过中间片段。

`manifest/fragment_chains.tsv` 保留来源成员、片段数、query 覆盖、编码缺口、重叠去重长度和状态；`physical_linkage=unverified` 明确表示未证明这些 contig 在真实基因组中的物理连接。结构重注释通过也不等同于同一拷贝或读段连接证明。`fragment_groups.tsv` 保留拼接首尾端点，完整成员以 `fragment_chains.tsv` 为准。

缺少剪接边界、存在拷贝冲突或尚未组装出的外显子，都可能导致拼接失败。补 N 不估计真实内含子长度，也不会恢复不存在的编码序列。`--gene-fragment-padding 0` 关闭拼接输出，诊断表仍保留候选链。

### 独立恢复短编码片段

Exon 模式自动在通过候选筛选的样本 DNA 上进行六框搜索。即使所选后端未给出基因模型，只要候选存在，仍可找回部分编码区。搜索以每个家族选定的蛋白为坐标，每个阅读框只翻译一次。先快速排除参考中不存在的五肽，再对可能命中的五肽做完整匹配。两端各需一个在该蛋白中唯一出现的精确 5 aa 锚点。10 aa 窗口要求完全匹配，16 aa 窗口最多允许一个内部氨基酸替换。两条肽段各需至少五种标准氨基酸。这里只接受无缺口的局部命中。

同一位置重复命中的窗口会合并。来源重叠但坐标、链或阅读框冲突时放弃对应片段。独立片段（`independent`）必须全部落在没有编码证据的区域。若命中与已有模型部分重叠，所有已知碱基必须一致，补入的完整密码子必须翻译为相应的参考氨基酸。输出保留样本本身的核苷酸序列。补入部分不能重复使用已接纳模型的来源外显子，也不能覆盖独立片段。

同一条候选序列跨过 1–9 个密码子的缺口，且左右两侧各有至少 5 个连续匹配的已知密码子时，标记为 `internal_gap`。其余情况要求补入至少 5 个密码子，且至少一侧有 5 个连续匹配的已知密码子，标记为 `partial_overlap`。锚点只取自原有模型。片段 TSV 的 `method`、`left_anchor_aa` 和 `right_anchor_aa` 分别记录补救方式和沿编码方向的左右锚点长度。冲突碱基填 N，重复观测不会提高票数。若后端只报告了一个单外显子命中，但该肽在对应参考中精确重复，则标注 `ambiguous_peptide_position`，不用于 SCO 定位。此检查不保证区分所有旁系同源拷贝。

在上述补救完成后，再检查两类证据。两者使用相同的初始掩码，只向原先完全缺失的密码子补入样本 DNA。不会用本轮新片段继续延伸，分歧碱基仍记为 N。片段表新增 `support_id`，无补充证据时该列留空。

- `joint_overlap` 表示跨候选序列延伸。已定位片段末端须有连续 7 个密码子，对应的七肽在目标蛋白中唯一且含至少 5 种氨基酸。另一候选的正反链合计只允许一处完全相同的 21 nt 重叠。沿同一阅读框连续延伸至少 3 个密码子，翻译须与目标蛋白一致，且不重复利用既有外显子或局部片段的来源区间。`support_id` 记录提供锚点的候选编号。该证据不能确定物理连锁或单倍型。
- `projection_bridge` 表示恢复原先因局部相似度过滤而缺失的 1–9 个氨基酸位置。所有最优蛋白比对必须给出相同、连续的坐标。两侧各需 3 个保留的相同残基，并在同一个样本外显子内连续得到支持。补入密码子的翻译必须匹配来源或目标蛋白。`support_id` 记录来源蛋白编号。比对存在歧义、插入缺失或参考整体同源性不足时不做此项补救。

- `exon_fragments/<family>.fasta` 和同名 TSV 给出新增片段及来源。来源核酸与参考蛋白坐标均为 0 起始、右端不包含的区间。负链序列已反向互补。片段没有经过剪接边界验证，不进入完整 CDS 或自动 resolve。
- `sco/<family>.fasta` 合并原有模型与新增片段。缺失一个编码位置时保留三个 N，不按内含子长度插入 N。`fragment_scaffolds/` 中的固定间隔仅用于展示片段的参考顺序。
- 可选的 `--gene-protein-reference` 目录中，含 `-` 的同名 `.faa` 文件视为已有蛋白多序列比对。各行必须等宽、ID 唯一且至少有一个氨基酸。注释使用去掉缺口的蛋白，另在 `sco_aligned/` 按每个比对列三个核苷酸输出。各参考的模型直接投影到对应列，补充片段沿用所选蛋白的映射。未提供外部比对时只在内存中构建主参考坐标的星形比对。

#### 多参考补救和旁系同源风险

完成上述补救后，系统按家族将参考蛋白对齐到同一条主参考。默认的星形比对仅保留所有最优双序列比对一致的主参考坐标。若提供外部 MSA，则额外要求对应列一致。主序列不为插入增加坐标。末尾为 `__auto1` 至 `__auto6` 的同一来源按一组计，其他 ID 分开计。若希望按物种解释支持数，请每个物种提供一个代表蛋白。程序不从序列判定物种。

- `msa_star` 和 `msa_supplied` 只补原投影因局部相似度过滤而未确定的密码子。来自同一候选的连续五肽需要至少三组参考在同一位置支持，且至少包含四种氨基酸。缺口最长 9 个密码子，两侧须各有 2 个连续已知密码子与候选 DNA 完全吻合。每个新增密码子单独记一行，`support_id` 是来源蛋白 ID。
- `short_exon` 再次搜索双链六框，只接受 6–9 aa 的精确命中。首个五肽必须在主参考中唯一，每个五肽窗口均需至少两组参考支持。6–7 aa 要求编码方向两侧同时出现 AG 和 GT，8–9 aa 至少一侧吻合。`support_id` 记录观察到的边界。这是短编码片段证据，不能单独确定剪接。
- `sco_qc/<family>.tsv` 按样本报告参考组数、可比较候选对数和风险对数。使用唯一的完整包含关系合并等价候选，候选内部存在分歧的密码子不参与比较。共享至少 10 个密码子、至少 4 个碱基不同、至少 3 个氨基酸不同且比例达到 10% 时标记 `possible_paralog`。每个样本和家族保留所有风险对的氨基酸差异位置并集，并按共享长度优先列出最多 8 种差异模式的代表。坐标从 0 开始，区间右端不含。共享区间可以不连续。`no_comparable_pair` 表示没有足够重叠，`no_flag` 表示已比较但未达到阈值。此检查不修改序列，也不能区分所有等位变异、错误比对或旁系同源。


可用 `scripts/validate_exon_fragments.py` 检查安装后的程序。详见[验证记录](development/exon-fragment-validation.md)。

### 超长内含子与未连接的片段

在 Exon 注释中，若没有完整的选中模型或已验证的补 N 拼接，TipSeek 可将同一蛋白参考上顺序明确、互不重叠的命中写入 `fragment_scaffolds/<family>.fasta`。片段可来自不同 contig，也可来自同一 contig 上同链、共线且间隔超过 `--gene-max-intron` 的独立命中。每个片段保留样本中实际观察到的基因区间并转至转录方向。片段间默认插入 100 个 N，数量由 `--gene-fragment-padding` 决定，设为 0 可关闭。无需按真实内含子长度增加参数。

N 是未知区间的占位符。它可能覆盖内含子或缺失的编码区，不能用于推断长度、剪接位点或拷贝归属。输出标记为 `reference_ordered_unvalidated`，仅供单独使用，不进入 CDS、SCO 或自动 resolve。两端都必须有独立的合格命中。若存在竞争路径、搜索截断或支持连接的方向与 reads 证据冲突，则不采用该连接。没有跨越整个内含子的 reads 仍可输出。

`manifest/fragment_scaffolds.tsv` 逐片段记录来源 contig、链方向、参考蛋白位置、原序列位置、输出位置和前置 N 数。区间均从 0 起算，右端不包含在内。

## CDS 完整度

覆盖率扣除 miniprot 的 query 插入（`I`）或 Exonerate 的 query-only `G`。到达参考两端但内部有缺口的模型标为 `internal_partial`，不再误标 `complete`，也不能通过完整补 N 验证。该标记描述相对参考的差异，不代表该物种一定缺失了外显子。


## reads 支持与新增片段预筛

无参考核苷酸种子的图片段不会跨分叉猜测连接，来源在 `candidate_assembly.tsv` 中标为 `assembler_seed_position=-2`。仅此类新增候选先做六读框蛋白预筛：至少一个 10 aa 窗口有 8 个一致残基，双方窗口均至少含 4 种氨基酸。未通过的候选记录为 `protein_screen_rejected`，原序列保留在 gene 候选文件；原有参考锚定候选不受该预筛影响。这会保守地放弃只有低复杂度或不足 10 aa 连续编码证据的独立救援片段，不等同于证明该片段非编码。

注释默认从每个样本的 `filtered_pe/` 读取首次招募的全部配对读段。双端 FASTQ 输入可在 Exon 全流程中选择 [TSR 紧凑存储](filter_ZH.md)，默认仍使用 GM2。

```bash
tipseek --assembly-mode exon --read-storage tsr -f samples.tsv -r refs -o exon_output -p 4
```

单独注释时可用 `--gene-reads-root` 指向原工作流目录（底层为 `gene_workflow annotate --reads-root`）。程序按样本识别 `reads.tsr`，没有 TSR 时读取家族级双端 GM2 或 FASTQ（可用 gzip 压缩 FASTQ）。FASTQ 会检查配对名称和数量。GM2 依赖写入时的配对顺序。无读段时记为 `reads_unavailable`，缺失单侧、配对不一致或混放 TSR 和旧格式时会报错。

检查在一个家族的所有原始候选上只建立一次索引，不将 reads 比对到人工 N 边界。当前采用保守的全长、无 indel 比对：reads 至少 90 nt，最多 4 个替换，且与次优位置至少差 2 个替换。重复种子或搜索超限不判断唯一性。相同位置和方向的 read pair 去重；用于连接判断的两端都必须完全处于各来源的外显子内，并在定向片段中相向。至少两个不同位置的低错配 pair 记为 `paired_read_support`，仍不是物理连接证明。没有桥接短 reads 时记为证据不足，不因超长内含子无法跨越就判错。

借鉴 HybPiper 的不对称错配检查：一端全匹配、另一端有 3–4 个替换，累计至少 5 个去重 pair 且多于低错配支持时，记为 `discordant_read_warning`，阻止该链导出和自动补 N 接纳。该告警不是错误合并率；当前不建模碱基质量、indel 或插入片段长度，不是完整 reads 比对器。方向冲突另行报告。

两种后端均采用 GeneMiner2 式的 SCO 任务池：`-p` 控制同时处理的 SCO 数量（最多 64），每个任务处理一个完整 SCO，完成后立即领取下一个；每次比对使用一个线程；队列收尾时，剩余 SCO 可在共享 CPU 总预算内借用空闲核处理候选，不把 SCO 并发数与候选并发数相乘。各任务使用独立目录，最终按样本、SCO 和候选顺序合并。实际调度记录在 `manifest/execution.tsv`，完成进度定期写入日志。

新增 `manifest/read_audit.tsv`、`fragment_read_support.tsv` 和 `completion_audit.tsv`。内部拼接保留模型两侧最多 120 nt 真实侧翼，外部末端保持原有序列；实际裁剪坐标记录在 `join_sources.tsv`。补 N 后仍需通过完整模型和全部来源的结构复核。

## 主要参数

| 参数 | 默认值 | 含义 |
| --- | ---: | --- |
| `--gene-protein-reference` | 自动推导 | 可选 `.faa` 目录；同名 family 覆盖自动翻译 |
| `--gene-exon-backend` | `miniprot` | 独立后端：`miniprot` 或当前 PATH 中的 `exonerate-rs` |
| `--gene-sco-reference` | 自动选择 | SCO 坐标骨架的参考记录 ID；必须唯一匹配 |
| `--gene-miniprot` | `miniprot` | miniprot 可执行文件 |
| `--gene-max-intron` | `50000` | 传递给所选注释后端的最大 intron 长度 |
| `--gene-min-model-coverage` | `0.20` | 常规 partial model 的最低蛋白覆盖度；仅补 N 尝试允许 1-aa 离散容差 |
| `--gene-complete-coverage` | `0.80` | complete model 最低覆盖度；仍要求覆盖蛋白两端 |
| `--gene-fragment-padding` | `100` | 相邻片段间的 N 数，适用于拼接验证与片段支架输出；`0` 关闭拼接 |
| `--gene-reads-root` | 当前工作流输出 | 含各样本配对招募 reads 的工作流目录 |
| `--gene-flank` | `0` | `genes_flanked/` 两侧加入的实测碱基数；不会补 N |

## 输出

```text
exon_output/
├── gene/                         # 恢复候选与 family 汇总
└── exon/
    ├── sco/                      # 每个样本每个 SCO 一条参考顺序序列；缺失和冲突为 N
    ├── cds/                      # 可进入 resolve 的 CDS；exon 中无补入的 N
    ├── proteins/                 # 与 cds/ 一一对应
    ├── exons/                    # 每个受支持 CDS exon 一条记录
    ├── introns/                  # 每个预测 intron 一条记录
    ├── genes/                    # 实测单 contig gene span
    ├── genes_flanked/
    ├── supercontigs/             # 已选 span；验证拼接可含 intron N
    ├── gff3/                     # 标准化 gene/mRNA/exon/CDS/intron 层级
    ├── raw_miniprot/             # 仅 miniprot 后端
    ├── raw_exonerate/            # 仅 exonerate-rs 后端
    ├── models/
    │   ├── gene_models.tsv
    │   └── gene_segments.tsv
    ├── manifest/
    │   ├── reference_translation.tsv # 自动 frame/strand 选择审计
    │   ├── derived_proteins/     # 实际使用的自动推导蛋白
    │   └── ...                   # candidate、ID、warning、fragment 与命令审计
    └── unresolved/
```

参考来源和 frame 选择查看 `manifest/reference_translation.tsv`；模型状态与 eligibility 查看 `models/gene_models.tsv`，坐标与 splice class 查看 `models/gene_segments.tsv`，所有补 N 尝试查看 `manifest/fragment_groups.tsv`。后续运行：

```bash
cli/tipseek gene-resolve --gene-input exon_output/exon -o gene_resolved -p 8
```

resolve QC 以及 strict/multicopy 物种树推断见 [gene 工作流说明](gene_ZH.md)。

## 可选 Exonerate 对照（第一、二阶段）

增加 `--gene-exonerate-shadow` 可对每条候选及已尝试的补 N 派生序列运行独立的 protein2genome 比对。此选项仅在 exon 模式可用；未指定时不调用 Exonerate，也不产生对照文件。默认通过当前环境的 PATH 查找 `exonerate-rs`，无需指定路径；当前不随 TipSeek 打包。

```bash
cli/tipseek exon -f samples.tsv -r family_reference \
  -o exon_output -p 8 \
  --gene-exonerate-shadow
```

这一阶段仍完全由 miniprot 及现有质控决定 CDS、模型接纳和补 N 结果。对照仅使用 Exonerate 的 `protein2genome --exhaustive no --subopt no --score 1 --revcomp yes`，最大 intron 沿用 `--gene-max-intron`。每次比对最长 60 秒，进程失败、超时或无效输出写入审计，不作为“无命中”，也不替代主模型。文件系统写入等工作流错误仍会正常报错。

新增输出：

- `manifest/exonerate_shadow.tsv`：逐蛋白汇总 miniprot 原始模型数量、Exonerate 命中数量、匹配数量及各 Exonerate 命中的分数、坐标、CDS 区间和移码操作数。`stage` 区分 `candidate` 与 `padded_join`；所有区间均为 0-based、左闭右开，负链区间也按基因组坐标升序表示。
- `raw_exonerate_shadow/`：可执行文件版本响应、每次运行的参数、输入快照、stdout、stderr、执行状态与耗时，便于在 `.work` 清理后复查。

`reported_hits_match` 只表示每条**已报告的 Exonerate 命中**都能找到蛋白区间、方向、基因组跨度和 CDS 区间相同的 miniprot 原始模型，不表示双方候选集合、CDS phase、identity、结构质量或最终接纳结果等价。Exonerate 当前只报告最佳路径，miniprot 可报告多个模型；移码操作数也不保证与 miniprot 计数定义一致。`coordinate_difference` 是待核查差异，不自动判定哪一方正确。执行失败、仅一侧命中和双方无命中分别报告。

现已统一带引擎来源的比对证据与结构检查；后续阶段将验证模型竞争和指标定义，再开放独立后端选择。

第二阶段另在每个对照目录写入 `normalized_models.tsv`，通过统一结构检查生成 CDS 阅读框、翻译蛋白及质量状态。identity 明确按 M/S 对齐氨基酸对计算，排除缺口；替换矩阵 positive 比例缺失时记为 `.`。这些模型只用于审计，不参与模型选择和补 N 决策。

完整状态现在要求比对覆盖参考蛋白两端；少量末端缺失也会标为 `terminal_partial`，并记录 `query_start_truncated` 或 `query_end_truncated`。参考以 M 开头而重建蛋白起始不一致时，记录 `reference_start_mismatch`；这类部分模型不能验证完整补 N 拼接。`complete` 是结构与参考覆盖分类，不是生物学准确性的保证，miniprot 也不作为真值。

## 独立 Exonerate 后端

在 exon 命令中添加 `--backend exonerate-rs`，即可让 Exonerate 独立负责候选注释、模型选择及补 N 重注释。程序直接从当前环境 PATH 调用 `exonerate-rs`，不接受或要求 Exonerate 路径；此模式不需要 miniprot。未指定后端时仍使用 miniprot。此选项不能与 `--gene-exonerate-shadow` 同时使用。

```bash
cli/tipseek exon -f reads.tsv -r references -o exon_output -p 8 \
  --backend exonerate-rs
```

组件也可直接处理已有候选：

```bash
gene_workflow annotate --backend exonerate-rs --input gene_output/gene \
  --nucleotide-reference references --out exon_output/exon
```

两种后端使用共同的结构质控和拼接验证。`raw_exonerate/` 保存原始 vulgar、输入快照、参数、退出状态和 stderr；`manifest/backend.tsv` 记录引擎、版本及 identity 口径，`command_provenance.tsv` 记录实际调用。Exonerate 的 identity 按 M/S 对齐氨基酸对计算，未知 positive 值记为 `.`，不会伪造 PAF。常规模型、CDS、蛋白、GFF3 和 resolve 输入布局保持一致。

当前采用 `protein2genome --exhaustive no --subopt no --revcomp yes`，每次比对有 60 秒超时；`-p` 用于 SCO 任务池并行，最多 64 个 SCO 同时注释；SCO 内的 Exonerate 比对逐个独立执行，单次比对保持单线程。程序不可用时会在清理旧输出前报错；单个候选运行失败标记为 `exonerate_failed`，无命中单独记录，无法解析的输出会终止任务。当前最佳路径搜索不保证找全重复位点，其候选集、打分和末端处理与 miniprot 不等价。后端速度和接纳数量不能用来代替准确性验证。

补 N 复注释的逐模型诊断保存在 `manifest/padded_models.tsv`，包含参考蛋白覆盖区间、模型状态、质量标记和未通过的拼接判定条件；可据此区分缺失首尾残基、剪接缺陷和跨 N 区域失败。两种后端的 CDS 可能因是否保留末端终止密码子而相差 3 nt，不能仅凭文件不一致认定剪接结果不同。


## 按 SCO 汇总外显子

主要恢复结果为 `exon/sco/<SCO>.fasta`：每个样本、每个 SCO 一条序列，按固定参考编码坐标排列；缺失或不同候选间不能消除的碱基冲突用 `N`。不会用参考碱基补缺，也不会因整条 CDS 未通过模型选择而丢弃结构合格的短片段。该序列是参考坐标上的证据汇总，不代表已验证的单一拷贝、分相 CDS 或真实跨 contig 连接。

`--gene-sco-reference reference_id` 固定该 SCO 文件内的参考记录；底层对应 `gene_workflow annotate --sco-reference reference_id`。未指定时按有效命中的唯一残基覆盖与一致性加权选择参考，并限制异常参考长度的影响；同一个 SCO 在整个样本组中使用同一参考。匹配必须唯一，不匹配时报错。其他参考的命中通过保守蛋白坐标映射投影到该参考：插入、重复区多解和弱锚点不填入样本碱基，同一原始密码子对应多个位置时填 N。选择参考时重复或被包含的命中不会重复增加支持度，冲突证据仍保留为 N。

两后端保留逐残基到样本 CDS 的映射，插入不会推移下游坐标，参考缺失位置保留 N，跨剪接位点的密码子仍占一个参考密码子。参考编码区中的样本插入不进入固定长度汇总，但原始模型保留。参考末端含终止密码子时保留对应三个位点，只填入实际观察到的样本终止密码子，否则用 NNN；不会复制参考终止密码子。若参考经过自动反向或移框翻译，坐标以所选编码翻译为准，详见 `reference_translation.tsv`。

审计文件：`manifest/sco_recovery.tsv` 记录参考、实测/缺失/冲突碱基和无法映射的模型数；`exon_candidates.tsv` 与 `exon_candidate_sources.tsv` 保留坐标、模型来源、边界与 reads 支持，不另拆分交付外显子 FASTA。单端唯一比对也计入外显子支持，但不等于双端跨 contig 证据。内部剪接边界和未验证的比对终点分开记录。旧的模型、GFF、`exons/` 等目录保留用于诊断，主要汇总结果请使用 `sco/`。


<a id="sco"></a>

## 从已有 Exon 结果重建 SCO

**Standard** 是 `tipseek sco` 的默认模式，复用已有比对和家族双端读段。**Sensitive** 增加多参考蛋白校验，再扫描完整双端文库，适合缺失较多的样本。两种模式都不会重跑注释。

```bash
cli/tipseek sco --run exon_output -o sco_standard -p auto
cli/tipseek sco --run exon_output -o sco_sensitive --sensitive \
  --panel family_reference --library libraries.tsv -p auto
```

请先保留 `exon_output/gene/`、`exon_output/exon/` 和各样本的 `filtered_pe/`，完成 SCO 重建再清理中间文件。输出目录须位于原分析目录之外且尚不存在。结果写入 `sco/<家族>.fasta`，缺失或无法裁决的位点保留 N。

Sensitive 使用带表头的制表符分隔文件。每个样本一行，第一列与 `exon_output/gene/samples/` 下的目录名完全一致。读段路径可以是绝对路径，也可以相对表格所在目录。示例中的 `1_Sample` 和文件名需按实际情况替换。

```bash
printf 'sample\tread1\tread2\n1_Sample\treads/R1.fq.gz\treads/R2.fq.gz\n' > libraries.tsv
```

Standard 可选用 `--panel`，Sensitive 必须提供。面板每个家族一个核酸 FASTA，包括没有候选序列的目标。对比两种模式时应使用同一面板和主参考。Sensitive 可能引入额外分歧，更多非 N 碱基不能单独证明直系同源关系。

若注释、候选与读段分别存放，使用 `--annotation DIR`、`--input DIR` 覆盖默认的 `<run>/exon`、`<run>/gene`，`--run` 仍指向家族读段根目录。用 `--backbone exon_output/exon/manifest/sco_recovery.tsv` 固定主参考。文库须为配对顺序一致的 FASTQ，可用 gzip 压缩。为整库筛选预留临时磁盘空间。

### 兼容旧脚本

独立组件 `gene_workflow recover-sco` 保留旧模式别名。未指定模式时沿用旧版行为。以下命令只重建缓存，不启用新入口的默认读段补回。

```bash
cli/bin/gene_workflow recover-sco --annotation output/exon --input output/gene \
  --out recovered_sco --threads 16
```

使用 `--sco-backbone-manifest output/exon/manifest/sco_recovery.tsv` 固定每个 SCO 原有参考，便于比较投影前后的恢复率。该操作读取保存的原始比对、候选 DNA 和参考蛋白，不重新招募 reads、组装或运行比对。缓存不完整时会报错；应提供原注释对应的候选 DNA。`manifest/reference_projection.tsv` 记录映射状态，`sco_selection_control.tsv` 提供仅修复参考选择的对照。

对跨 contig 的冗余证据，只在短 contig 全长（至少 30 nt）唯一、精确地包含在长至少 30 nt 的另一条实测 contig 中时比较竞争模型，支持反向互补。只有原有的高一致性、额外信息量和完整密码子包含条件同时满足时才剔除弱模型；不同碱基、重复位置和近似并列仍保留歧义。该处理不证明同一拷贝的物理连接。

reads 支持检查允许 read 含 N，但每个 N 消耗一个不匹配，不能删除或充当通配符。仍需完整比对、唯一定位以及与次优位置的差距；短 contig 在 read 中的精确包含仅提供局部序列支持，不作为双端连接证据。

缓存重放可加 `--reads-root output`，从原有成对 reads 重算拼接链证据，在 `chain_audit/<sample>/<SCO>.tsv` 输出有无歧义、搜索限制和双端支持。该诊断不会把候选链直接写进 SCO 序列，也不会填补未知碱基。常规流程先规划链再做全局模型竞争；对已经筛选过的模型重复规划时，会在单一参考内重新计算竞争状态。

蛋白比对未包含终止密码子时，SCO 汇总可从同一原始 contig 紧邻的同框三碱基恢复样本终止密码子：末端必须有唯一、完全一致且含至少五种氨基酸的 10 aa 锚点，投影连续，没有末端编码缺口。不会向下游搜索、跨 contig 寻找终止密码子或复制参考序列；不同实测终止密码子的分歧仍为 N。只有参考 CDS 本来包含终止密码子时才输出这些坐标。

对原先未通过普通蛋白筛选的 30–59 nt 实测候选，若至少两条坐标去重、唯一定位的 reads 合计覆盖整条 contig，可用含至少五种氨基酸的精确 8 aa 锚点补充筛选。重复放置或方向/阅读框不一致会拒绝；仍需运行所选后端并通过原有模型和参考投影检查。没有 reads 时不启用这条补救路径，短 contig 覆盖不等于跨 contig 配对支持。该机制不推断不存在的微外显子。

拼接图的路径筛选在确认超过保留上限时停止比较剩余路径；因候选已排序且保留集合只追加，该优化保持前 64 条路径、搜索受限标记和歧义判定不变，不通过放宽冲突或剪接条件来提速。

从 v1.6.11 起，手动执行 `recover-sco` 时请指定全新的独立输出目录。允许输入样本子集。空输入或未匹配到位点会报错。新注释的 `manifest/replay.tsv` 记录候选 DNA、蛋白参考和原始比对等文件的路径、大小和修改时间。若大小与修改时间均未变化，内容修改可能无法识别。修改输入后请重新注释。缺少清单的旧缓存会触发警告。

### 两种模式共用的读段补回

Standard 和 Sensitive 自动识别 `<run>/<样本>/filtered_pe/reads.tsr`，也可读取该目录下的 `<家族>_{1,2}` 文件（.gm2、.fq、.fastq、.fq.gz 或 .fastq.gz）。两种模式都使用首次招募的完整家族读段，无需导出 FASTQ，也不使用组装位图 `reads.keep`。Sensitive 还需通过 `--library` 提供原始双端文库。准备重建 SCO 时，请勿在 Exon 阶段使用 `--cleanup-intermediates`。缺失样本目录、单侧读段或配对不一致会报错。没有读段的家族保留既有判读或全 N。

严格恢复和自适应恢复共用六框翻译及五氨基酸种子查询结果，分别判断竞争命中并统计支持度。Sensitive 在拷贝判别后复用家族读段及其翻译。单个样本的单个家族若需暂存超过 2 MiB 的数据，程序会从原始读段文件重新读取整个家族。两条路径都使用更新后的掩码。请在命令结束前保持读段文件不变。

1. 对两端 reads 做六框搜索，招募覆盖缺失密码子的精确肽段。两端五肽必须唯一，肽段至少含五种氨基酸，已知碱基必须一致。排除阅读框竞争。6–7 aa 要求同时出现 AG 与 GT，8–9 aa 至少一侧吻合。
2. 在固定编码坐标上按 18 nt 窗口组装。每对 reads 和每个投影起点最多计一次。仅短片段支持时至少需要两个起点，其他情况至少三个。相邻窗口须有 15 nt 完全相同的重叠。遇到冲突分支中止延伸，已知碱基和冲突掩码不变。参考只用于定位，不反译填充。
3. `read_rescue/<家族>.tsv` 报告输入及招募对数、分支数和局部片段。对数在每条片段中重复，同一样本和家族只统计一次。坐标以 0 起始且右端不含。片段可能含已有锚点和 N，以 `added_nt` 统计净增量。最小支持起点数最多记录到 32。仅来自短片段的路径标为 `short_consensus`，不据此断定剪接、物理连锁或完整转录本。
4. `candidate_scores/<家族>.tsv` 对合并唯一包含关系后至少有 10 个明确密码子的候选评分。C 为明确密码子数，M 为与主参考氨基酸匹配的数量，D 为落在该家族分歧风险坐标的数量。分数为 `100 × M / (C + 10) × (1 − D / C)`，仅用于排序复核补救前的证据。分数未经概率校准，不自动选择正交拷贝或覆盖冲突。

### 拷贝分群与低覆盖补回

**候选路径**。在合并前提取坐标唯一的观测。候选需含至少 10 个明确密码子。按长度从长到短处理，只有与唯一一组重叠至少 10 个密码子且所有重叠碱基一致时才并入。分组是局部兼容性假设，组数不能解释为基因拷贝数。只有竞争组共享至少 10 个密码子，至少 4 个碱基和 3 个氨基酸不同，且氨基酸分歧比例至少为 10% 时，才对争议位点比较路径。

动态规划在可比较位点上为匹配主参考的氨基酸加 1 分，切换组扣 4 分。遇到证据不足的争议位点或前后没有共享候选组时断开。前后向计算比较给定密码子和其他密码子的最优路径。领先至少 3 分且匹配参考氨基酸时才进入读段复核。所有候选在相同窗口内都须有连续 6 个密码子。选中组的 18 nt 序列需由至少 3 个不同读对和起点支持。若竞争密码子也有读段支持，或同一拟选组在前后 5 个密码子内有竞争证据，则保留 N。实际输出序列还必须保留对应的 18 nt 支持窗口。若窗口含 N 或与样本读段不符，撤回该选择并重新检查相邻窗口，直到结果稳定。补救完成后才写回 `base_conflict` 掩码中的碱基，不覆盖明确碱基或 `coordinate_conflict`。

**低覆盖补救**。严格和扩展流程均从原始缺口出发，后者仅填前者还未恢复的区域。完整匹配并与至少 3 个连续样本密码子一致时，可接受 2 个独立起点。容错肽段长度至少为 14 个氨基酸，最多一个内部替换，两侧各需至少 5 个精确匹配且两端五肽定位唯一。容错窗口有样本锚点时至少需 3 个起点，否则需 4 个。保留分支、读框和已知碱基检查。支持数按读对和起点去重，不使用 Phred 权重。没有证据时保留 N，参考蛋白不提供输出碱基。

**结果复核**。`sco_copy_qc/<家族>.tsv` 的 `aa_0` 为从 0 开始的密码子坐标，无可比竞争时记为点号。`groups_and_codons` 列出组号、候选和密码子。`proposed_group`、`selected_group` 分别记录路径提议和通过复核的组，点号表示未选择。`margin` 是分差，不能视为概率。`chosen_starts` 和 `rival_starts` 为窗口支持起点数，最多计至 32。没有可比较窗口时两者也会为零。`nearby_rival` 标记相邻竞争证据。`context_veto` 标记最终序列未保留支持窗口而撤回的选择。`read_rescue` 中的 `adaptive_path` 和 `tolerant_path` 标记新增路径，含容错窗口的混合路径归为后者。片段可重叠，用 `added_nt` 统计增量。分组不能区分所有等位变异和旁系同源拷贝，尤其当参考偏向另一拷贝且目标读段缺失时。

### 可选的 Sensitive 整库招募缓存

对相同的文库和参考面板重复运行 Sensitive 时，可以在运行和输出目录之外指定一个可信、可写的缓存目录。默认不创建持久缓存。Standard 不使用此缓存。

```bash
export TIPSEEK_LIBRARY_CACHE="$PWD/library_cache"
TIPSEEK_SCO_PROFILE=1 cli/tipseek sco --run exon_output --mode sensitive \
  --panel family_reference --library libraries.tsv -p 16 -o sco_sensitive_new
```

首次运行按样本压缩保存各家族的有序双端序列，再次运行时使用新的输出目录。缓存不包含原始 FASTQ 的名称或质量值，也不保存最终 SCO。请保留原始文库。缓存中含有样本序列，请按原始数据的访问权限管理。

缓存核对格式版本、样本、家族列表、参考文件及有序 R1/R2 的规范路径、大小和修改时间。在 Unix 上还核对设备、inode 和状态变更时间。读取时校验压缩流，条目缺失或损坏时重新扫描。为避免每次重读整库，输入识别依赖文件系统元数据。若存储系统可能在替换内容后保留这些信息，请使用新缓存目录。设置 `unset TIPSEEK_LIBRARY_CACHE` 可关闭缓存。

`SCO_LIBRARY_CACHE` 按样本报告命中、未命中和关闭缓存的数量。命中率为 `hits / (hits + misses)`。分母为零时不计算。分阶段计时中，`wall.library` 包括索引、扫描和缓存读写，`wall.rebuild` 记录后续重建。投影缓存独立统计。

### Sensitive 的额外步骤

- **多参考校验** 合并同一来源的翻译记录，排除主参考来源，合并完全相同的投影行。每列至少两个来源支持且占有效票数的三分之二才采纳。其余列在拷贝判别时弃权，招募读段时沿用主参考。来源 ID 未必对应独立物种。所有新增碱基均来自样本证据。
- **整库补回** 未命中缓存时扫描每个文库一次，按固定规则抽取正反链统一编码的 19-mer。跨家族共享种子不投票，指向多个家族的读段对被排除。按家族去除与原读段池或此前入选读段完全相同的有序双端序列。整库补回的窗口至少需要一个新起点，整库读段不参与拷贝裁决。
- 两轮额外补回使用同一份初始缺失掩码。每个保留窗口至少需要三个不同起点，跳过已标记的冲突。整库结果不会覆盖多参考补回。可在 `sco_copy_qc/` 查看投票，在 `sco_extensions/` 查看来源，在 `manifest/library_scan.tsv` 查看整库汇总。家族统计列在各片段重复，仅计一次。跨片段累加使用 `added_nt`。解释新增序列前请参阅[验证记录](development/exon-fragment-validation.md)。
