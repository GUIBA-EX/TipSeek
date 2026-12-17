# 工作流调度架构（渐进式）

[English](workflow-architecture_EN.md)

> 本页记录调度层的设计与实现边界，供开发使用；用户可依赖的命令、默认值和输出以[命令行指南](../../manual/ZH_CN/command_line.md)与[输出说明](../../manual/ZH_CN/output.md)为准。下文已区分当前实现与仍属设计目标的部分。

## 目标

保持现有命令、结果目录和筛选/组装语义不变，将 CLI 从“拼接命令行”收敛为一个可验证的工作流规划器。算法仍由 Rust 原生组件完成；外部程序仅作为明确的可选适配器。

不实现通用 DAG 引擎。现有工作流本质上是“每样本线性阶段 + 可选的全体收尾阶段”；以此建模更小、更容易审计，也足够表达 rescue、验证和清理。

## 唯一入口

`tipseek` 负责解析参数、验证输入、生成计划、按样本并发执行，并在成功后运行 cohort、验证和清理。它不应理解某个组件的内部参数格式。

规划器先产生一个 `SamplePlan`（有序 `Stage` 列表），再产生零或一个 `CohortPlan`。每个阶段使用同一契约：

```text
Stage {
  id, scope(sample | cohort),
  inputs, outputs,
  component, arguments, resources,
  completion_check
}
```

阶段严格按列表顺序运行；`completion_check` 验证声明的产物是否真实存在且可读，不以进程退出码代替产物验证。只有所有样本计划成功后才执行 `CohortPlan`；失败时不产生看似完整的汇总结果。

实现时不把这些字段保留为自由字符串：`Component`、`ArtifactKind`、`Scope`、`CleanupPolicy` 使用枚举，文件位置使用 `PathBuf`，参数使用 `Vec<OsString>`。只有组件适配器可以把 `Component` 转换为 `cli/bin` 下的二进制名；因此用户参数、样本名和含空格路径不会在调度层被 shell 重新解释。

## 调用图

```mermaid
flowchart LR
  CLI[tipseek CLI] --> P[Planner]
  P --> S1[SamplePlan: sample A]
  P --> S2[SamplePlan: sample B]
  S1 --> R[Runner + manifest]
  S2 --> R
  R -->|all successful| C[CohortPlan, if required]
  C --> K[optional cleanup]
  R -->|any failure| F[keep evidence; no cohort or cleanup]
```

## 阶段产物

每个 `Stage` 只消费和产生具名的 `Artifact`，而不是约定俗成的目录：

```text
Reference | CandidateReads | FilteredReads | ContigSet
MitoEvidence | GeneCalls | RadMatrix | Report
```

组件注册表声明允许的输入/输出类型。例如 `refilter` 只能把 `CandidateReads` 变为 `FilteredReads`；`mito finalize` 必须同时得到 `ContigSet` 和同一批 `FilteredReads`。规划器在运行前检查类型和路径，杜绝把旧轮次、其他样本或错误格式的目录接入下游。

## 规范工作流

```text
gene（默认）/ exon
  MainFilter -> refilter -> original-rust -> gene classify/cohort
  exon only: -> miniprot or exonerate-rs annotation/structural validation

UCE（默认）
  ucefilter -> uce-rust -> rescue（默认一轮；可关闭或请求第二轮）

UCE（兼容模式）
  MainFilter -> refilter -> uce-rust -> rescue（默认一轮；可关闭或请求第二轮）

mito
  mito reference -> MainFilter -> collapse-baits -> text refilter -> uce-rust
  -> seed-contig rescue（若有）-> finalize -> circularity evidence

RAD
  probe（导入或 de novo） -> MainFilter -> refilter -> original-rust
  -> RAD finalize -> 可选 validate
```

`MainFilter + refilter` 是通用的多 bait 候选读取路径；默认 UCE 的 `ucefilter` 是其融合且面向 UCE 的替代路径。两者不可在同一计划中隐式混用。

| workflow | 工作流级阶段 | 每样本阶段 | 全体样本成功后 |
| --- | --- | --- | --- |
| gene（默认） | 构建或复用 MainFilter 字典 | `MainFilter → refilter → original-rust → classify` | `gene cohort` |
| exon | 构建或复用 MainFilter 字典 | `MainFilter → refilter → original-rust → classify` | `gene cohort → miniprot or exonerate-rs annotation/structural validation`，随后可选 resolve/tree |
| UCE 默认 | 无 | `ucefilter fast → fallback → uce-rust → rescue（默认一轮）` | combine / tree |
| UCE 兼容 | 构建或复用 MainFilter 字典 | `MainFilter → refilter → uce-rust → rescue（默认一轮）` | combine / tree |
| mito | `prepare-reference`、构建或复用字典 | `MainFilter → collapse-baits → text refilter → uce-rust → seed rescue（若有）→ finalize` | 无；每样本独立给出 circular 或保留的 linear 证据 |
| RAD | `probe`、构建或复用 MainFilter 字典 | `MainFilter → refilter → original-rust` | `rad finalize`，随后可选 validate |

## 调度边界

CLI 只选择 workflow，并交给 `Planner` 产生阶段。`Planner` 是唯一可以选择组件或构造组件参数的地方；`Runner` 只负责执行、记录和验证；领域组件只处理自己的输入。这样 `mito`、`gene`、`rad` 不再各自复制 MainFilter/refilter/assembler 的调度代码。

## 组件分层

```text
tipseek-cli
  Planner: 选择上面的规范工作流，生成 SamplePlan + CohortPlan
  Runner: 并发、失败汇总、profile、resume、cleanup
  Registry: 组件名、能力、输入/输出契约、版本

原生组件
  MainFilterNew | main_refilter_new | uce_filter
  main_assembler-original-rust | main_assembler-rust
  mito_workflow | gene_workflow | rad_workflow | build_consensus

可选适配器
  MAFFT / IQ-TREE / ASTRAL 等；输入输出必须写入 manifest
```

第一阶段不拆分现有 crate，也不改变 `cli/bin` 布局。仅新增 `Component` 注册表和 `Stage`，使现在的 `run(binary, args)` 成为唯一的组件启动点。

## 结果状态

当前 Runner 在 `workflow_status.tsv` 中只写两个运行终态：`succeeded` 或 `failed`，后者另带 `error_kind`。科学上的不完整状态由各领域结果表表达，例如 mito 的 linear/ambiguous、exon 的 unresolved 和 UCE 的 review/revert；这些证据不会因顶层命令失败而删除。未来若增加独立的 `scientifically_incomplete` 调度状态，必须版本化 manifest schema，不能静默改变现有批处理语义。

## 产物与恢复

当前 CLI 在输出根目录原子写入 `workflow_manifest.tsv` 与 `workflow_status.tsv`。manifest 记录 schema/tool 版本、命令、assembly mode、CPU 来源、参考与样本表的文件元数据、原始参数，以及每个 reads 文件的绝对路径、大小和修改时间；status 记录成功/失败与错误类别。

```text
workflow_manifest.tsv: field, value
workflow_status.tsv: schema_version, state, error_kind, commands, error
```

为每项分析使用独立目录。原生 UCE 的 `filter assemble` 支持样本级 `--resume`。保持原命令和样本表路径不变，在末尾追加样本行，或在中断后重新执行原命令并加上 `--resume`。程序核对软件、参数、参考、原样本的行号和名称、reads 规范路径、大小、修改时间及已登记结果。不得删行或重排。已完成样本的结果损坏时拒绝复用，请另建目录运行。其他支持通用复用的流程仍要求整次成功。独立命令 mito、profiling、population、te、RAD、gene-resolve 和 gene-tree 不支持通用复用。群体分析请用 `--population-start-at`。

缓存只用于纯函数阶段：MainFilter 字典、mito bait/reference、assembler reference cache。键必须包含内容 SHA-256、关键参数、组件版本和格式版本。样本 reads 过滤结果不跨样本复用。缓存写入使用临时目录后原子改名；失败或中断留下的条目永不视为命中。

## 并发与资源

首个迁移版本保持现有 `-p` 语义：它是并行 `SamplePlan` 数，原生筛选与组装阶段仍显式使用单线程，不在阶段内部再创建第二层并发。之后才为明确支持的原生组件引入 `--stage-threads`；其值由 `ResourceRequest` 声明。全局预算满足：

```text
sum(stage.threads) <= --stage-threads
sum(stage.memory_mib) <= --memory-limit-mib（若设置）
```

这样避免当前“样本 worker × 子工具线程”造成过度订阅。输出仍为每样本独立目录，cohort 输入及所有汇总固定按 sample 名字排序，保证可复现。

## 清理

清理由 Runner 在整个计划成功后执行，而非由组件自行删除。每个 `Stage` 显式声明可清理中间产物及最后消费者；Runner 先写 `cleanup_manifest.tsv`，再逐项删除，并将成功删除的记录标为完成。最终结果、原始 reads、参考、汇总和诊断报告永不列入可清理集合。

## 迁移顺序

1. 引入 `Component`、`Stage` 与 manifest，但让它们调用现有函数；输出逐字节不变。
2. 将 UCE 默认/兼容、gene、RAD 的共同 `MainFilter -> refilter -> assembler` 计划参数化。
3. 将 mito 的 prepare/recruit/refilter/assemble/finalize 表达为同一线性阶段计划；保留它的专属停止与闭环证据。
4. 为每个计划加入“旧调度 vs 新计划”的同输入对照：过滤 FASTQ、contig、summary 和退出条件均逐项比较。
5. 对照覆盖后才删除旧的重复参数拼装函数；不迁移算法，不强制 workspace 重构。

## 不做什么

- 不引入微服务、数据库或隐式后台守护进程。
- 不把所有候选结果强制统一成一个格式。
- 不因重构修改 canonical k-mer、过滤阈值、组装选择、闭环判定或输出顺序。
- 不把 MAFFT/IQ-TREE/ASTRAL 变成运行核心的硬依赖。

## 运行记录与结果验证

`workflow_status.tsv` 记录运行状态和时间。原生 UCE `filter assemble` 在每个样本完成后将记录大小和修改时间的文件清单原子写入 `.tipseek/uce/<generation>/`。保留此目录。根目录的 `workflow_outputs.tsv` 核对样本清单及批次报告。已清理的 filtered 和 filtered_pe 目录、后来添加的普通笔记不影响复用。新增未登记的 results/*.fasta 或已登记结果被改动时拒绝复用。遇到中断或失败，续跑会将未完成的样本移入该批次的 `partial-*` 目录，从过滤开始重算这些样本，并更新全批次汇总。旧版没有样本清单，需在新目录运行。独立运行 stats、consensus、trim、combine 或 tree 的运行记录位于 `.tipseek/workflows/<commands>/`。追加样本后请重新运行需要的下游命令。

原生 UCE `filter assemble` 输出 `sample_summary.tsv`。回收率为接纳位点数除以参考靶标文件数。拒绝数统计有拒绝原因或低质量标记的未接纳位点，near_tie_loci 只统计明确记录的跨靶标近似平分。rescue_net_bp 汇总救援报告中可用的长度差。

加 `--uce-flank-stats` 可生成 `uce_flanks.tsv`。以每个位点选中的探针为基准，记录其在索引中的正反链配对序号。仅当比对覆盖整条探针且一致性至少为 80% 时，才按参考方向统计两侧未对齐的样本碱基，否则为 NA。多探针靶标的统计不代表整个探针集合的外边界。≥100 和 ≥250 bp 的单位是单侧，每个位点最多计两次。bilateral_loci 统计两端均有侧翼的位点。

加 `--workflow-profile` 后，`resource_usage.tsv` 报告本次各样本的累计阶段耗时、子进程 CPU 时间、最高子进程 RSS 和清理后目录字节数。复用样本的时间和内存为 NA。`run_summary.json` 报告执行阶段（不含启动核验及最终报告发布）的耗时、CPU 时间和平均使用核数。max_process_rss_kib 取系统报告的主进程和子进程峰值中的最大值。sampled_tree_peak_rss_kib 是每 200 ms 抽样的进程树 RSS 之和的最大值，可能漏掉短暂峰值或重复计算共享页。两项分别报告，不能互换。
