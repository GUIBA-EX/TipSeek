# 输出文件

[English](../EN_US/output.md) · [项目总览](../../README_ZH.md) · [命令行指南](command_line.md) · [工作流指南](../../docs/zh/index.md) · [离线 HTML 报告](../../docs/zh/report.md)

本文档说明 TipSeek 的主要输出路径；各工作流审计表的具体字段与生物学接纳边界见对应工作流说明。[综合示意图](../../docs/assets/tipseek-vs-geneminer2-innovations.png)展示了主要路线之间的关系。

## 运行级 provenance

**workflow_manifest.tsv** 记录 schema/tool 版本、命令、assembly mode、CPU 选择、参考与样本表的文件元数据、原始参数和输入 reads 身份。**workflow_status.tsv** 记录运行状态和错误类别。原生 UCE 支持按样本续跑，其他支持复用的流程要求上次成功。

**workflow_profile.tsv** 仅在启用 `--workflow-profile` 时生成，用于记录时间与 I/O，不改变分析。**cleanup_manifest.tsv** 记录可清理和已完成的清理动作；可先用 `--cleanup-dry-run` 检查计划。

<a id="performance"></a>

### 性能报告

在 UCE 提取、Gene、Exon 或独立 SCO 重建时加上 `--workflow-profile`，成功后可在输出目录的 `performance/` 查看以下报告。

- `stages.tsv` 列出流程耗时和组件计时，单位为秒。多个工作线程的累计时间会重叠，不能相加当作总耗时。
- 使用紧凑字典的 Gene 和 Exon 任务还会在 `mainfilter.tsv` 中报告[索引分阶段耗时和进程累计峰值内存](../../docs/filter_ZH.md#mainfilter-index)。
- `memory.tsv` 分列单进程最高 RSS 与每 200 ms 采样的进程树 RSS 峰值，单位为 KiB。后者可能漏掉短峰或重复统计共享页。
- `storage.tsv` 按一级目录和文件汇总文件数、逻辑字节数和已分配字节数。统计时跳过符号链接和 `performance/`，不含随后写出的报告，也不代表临时空间峰值。
- `cache.tsv` 列出组件提供的缓存计数。有查询时报告命中比例，开启统计不会启用持久缓存。
- `summary.json` 汇总资源用量，适用时给出每秒处理的 Exon 候选数或每秒写出的 SCO 文件数。

## 单样本目录

输入样本表中的每个样本都会在输出目录下生成一个同名文件夹。

**uce_filter_summary.tsv**：逐 locus 自动选择审计表。`selection_mode` 为 `pass-through`、`core`、`rescue` 或 `legacy-fallback`；同时报告合格/已选 fragment、64-bin breadth、核心目标以及左右端候选与保留数。

**filtered_pe** 保存 Gene、Exon 和旧版 UCE 流程的首次招募读段。Gene 和 Exon 启用 `--read-storage tsr` 后，每个样本在该目录下生成一份 `reads.tsr`。请在组装、Exon 注释、SCO 重建和需要的 FASTQ 导出全部完成后再清理。

**filtered** 保存供组装使用的复筛结果。启用 TSR 的 Gene 和 Exon 流程只写入筛选位图 `reads.keep`，组装和导出时需配合同一样本的 `filtered_pe/reads.tsr` 使用。默认 UCE 流程直接写入交错双端 FASTQ。

**alignment_shadow.tsv**：仅在 `--uce-alignment-shadow` 下生成的逐 mate 内部比对证据，包括 identity、overlap、linked-mate、terminal 和参考坐标。**alignment_shadow_summary.tsv** 是对应的 per-locus 计数与 64-bin breadth 汇总。初始结果另存为 `alignment_shadow_initial*.tsv`；rescue 证据保存在对应 `uce_rescue_round_N/`。

**large_files**：进一步过滤时超过深度限制或文件大小限制的 reads。只有产生这类文件时才会出现。

**results**：逐样本主组装 contig。

**contigs_all**：组装器评估过的候选 contigs。

**contigs_all_low**：UCE 模式下保留的低支持延伸候选 contigs，仅用于检查，不会提升到主 `results` 目录。

**consensus**：可选 `consensus` 命令生成的一致性序列。

**blast**：可选 `trim` 命令生成的参考切齐结果。

**log.txt**：单样本日志文件。

**result_dict.txt**：每个 locus 的组装状态和 reads 支持摘要。

**ref_reads_count_dict.txt**：第一轮过滤阶段每个 locus 分配到的 reads 数量。

**uce_assembly_summary.csv**：UCE 模式下的单样本逐 locus 组装摘要，包含状态、最佳 contig 长度、reads 支持跨度、read count、read density、支持比例、侧翼平衡度、k-mer 深度指标、候选数和低质量标记。

**uce_rescue_summary.csv**：UCE 模式默认 rescue 阶段生成的单样本首轮至最终结果摘要；使用 `--no-uce-rescue-reads` 时不生成。

**uce_rescue_rounds.csv**：逐轮、逐 locus 记录 active/revert/terminal-side 决策、长度和 unique-read 增量；第二轮还记录左右新增长度、breadth、最大 gap、fragment 数、跨旧 core 边界 fragment 数及是否接受。`reverted_inverted_repeat` 表示该轮新引入达到当前阈值的精确倒置重复；`reverted_unsupported_internal_gap` 表示 rescue 新引入至少 40 bp、没有同一条 read 上连贯 k-mer 链支持的内部区间。两种状态都会逐 locus 恢复该轮备份。

**assembly_graphs**：仅在使用 `--assembler-graph-format gfa`、`dot` 或 `both` 时生成的逐 locus 压缩组装图；默认不生成。

## Marker profiling 输出

**marker_profile/marker_reference_support.tsv**：每条命中的参考序列一行。`hit_queries` 是相容 query 总数；`fractional_queries` 将共享 query 平分给候选；`singleton_queries` 是只与该参考相容的 query 数。

**marker_profile/marker_qc.tsv**：该样本的伪比对与运行参数汇总；计数单位是单条 FASTA/FASTQ query record。

**索引缓存内的 marker_reference_metadata.tsv**：reference ID、Themisto color 与可选 group 注释映射；文件位于所选索引缓存，而非每个样本的输出目录。

**marker_profile/marker_query_sources.tsv**：每条 query 的目标/非目标参考相容性和来源冲突。

启用 `--profile-copy-mode host|symbiont` 后，**marker_profile/its2_candidates.fasta** 保留接纳及未解决序列；**its2_candidates.tsv** 汇总覆盖、分相组分、诊断支持、拒绝原因及来源/参考范围注释。**its2_reference_spans.fasta** 保存样本比对区间，不补参考碱基；**assembly_graphs/marker.gfa** 保留组装图。`READ_SUPPORTED` 不代表已找回所有拷贝，`UNPHASED`、`PARTIAL` 仍为未解决结果。详见 [Profiling 指南](../../docs/profiling_ZH.md)。

## Gene 与 exon 输出

**gene/**：默认流程的 cohort 候选结果，包括 `family_summary.tsv`、`family_count_matrix.tsv`、`pseudo_sco/` 与 `multiple_candidate_families/`。

**exon/sco/**：每个 `<SCO>.fasta` 包含每个样本的一条参考顺序序列；缺失位置与未解决冲突用 N，不用参考碱基填补。此证据合并序列与可进入 resolve 的 CDS 分开，不代表跨 contig 的物理连接已经得到验证。`exon/manifest/sco_recovery.tsv` 记录恢复与冲突，`reference_projection.tsv` 审计跨参考投影，exonerate-rs 后端额外在 `backend.tsv` 记录引擎、版本与 identity 口径。原始比对按后端保存在 `exon/raw_miniprot/` 或 `exon/raw_exonerate/`。复用缓存的 `recover-sco` 用法见 [exon 指南](../../docs/exon_ZH.md)。

**exon/**：`--assembly-mode exon` 的结构结果，包括可进入 resolve 的 `cds/` 与 `proteins/`、保留坐标的 `exons/`、`introns/`、`genes/`、`supercontigs/`、`gff3/`、模型表、manifest 和未解析模型。自动参考翻译记录在 `manifest/reference_translation.tsv`，选中的派生蛋白保留在 `manifest/derived_proteins/`。

`gene-resolve` 与 `gene-tree` 写入各自显式指定的 `-o` 目录。模型状态、补 N 验证和完整 exon 目录树见 [exon 注释说明](../../docs/exon_ZH.md)。

## 线粒体输出

- `<sample>/mito/mitochondrial_assembly.fasta`：经审计的闭环序列或保留的 partial component；绝不使用参考补洞。
- `<sample>/mito/mitochondrial_standardized.fasta`：仅包含验证闭环结果，按可复现方式旋转和定向，不增加碱基。
- `<sample>/mito/mitochondrial_assembly_summary.tsv`：结构状态、`resolution_reason`、连接、junction 支持和歧义碱基数。
- `<sample>/mito/mitochondrial_evidence.json`：机器可读的 graph、mate-link、junction 和结构证据。
- `<sample>/mito/mitochondrial_feature_evidence.tsv` 与 `mitochondrial_mate_links.tsv`：feature-anchor 和已接受连接证据。

详见[线粒体说明](../../docs/mitochondria_CN.md)。保留的 linear 或 ambiguous 结果是证据，不是已验证闭环。

## RAD 输出

- `rad_reference/arms/`：每个 locus 的多等位 R1/R2 bait FASTA。
- `rad_recovery/`：逐 WGS 样本的招募、refilter 与组装证据。
- `rad_matrix/rad_sample_locus.tsv`：逐 sample × locus 的独立 arm 与联合恢复状态。
- `rad_matrix/recovered_arms/` 与 `paired_arms/`：严格验证前的未比对证据集。
- `rad_validated/rad_validation.tsv` 与 `strict_arms/`：逐 arm 验证结果和仅保留双 arm 均通过样本的矩阵。

详见 [RAD 说明](../../docs/rad_CN.md)。这些输出不会桥接 R1/R2 之间未测序的 insert。

## TE / repeatome 输出

- `03_annotate/annotation_evidence.tsv` 与 `repeat_families.tsv`：结构/分类证据和保守相似性 group。
- `03_interspersed/clusters.tsv` 与 `consensus.fasta`：overlap component 和供外部注释的 consensus candidate。
- `04_quantify/repeat_signal.tsv` 与 `repeat_landscape.tsv`：逐样本 signal 和 divergence proxy。
- `05_compare/repeat_superfamilies.tsv`：shared、taxon-shared 与 sample-specific 证据 group。

详见 [TE / repeatome 说明](../../docs/te_ZH.md)。稳定的 `unknown` 与 repeat signal 不是完整插入位点或全基因组拷贝数注释。

## 合并输出

**combined_results**：按 locus 合并不同样本恢复序列后的文件。

**combined_results/aligned**：`combine` 阶段生成的多序列比对结果。

**combined_trimed**：比对列过滤后的逐 locus alignment。默认由 trimAl 生成；使用 `--alignment-filter alifilter` 时由 AliFilter 生成；使用 `--alignment-filter none` 或 `--no-trimal` 时不会生成。

**combined_results.fasta**：比对列过滤前的串联 alignment。

**combined_trimed.fasta**：比对列过滤后的串联 alignment。

**failed_gene_trees.tsv**：溯祖树流程中单基因树构建失败的 locus 列表。

**failed_samples.tsv**：当任一样本在 filter、refilter、assemble 或 UCE rescue 阶段失败时生成。命令行流程会在写出该文件后停止，避免下游步骤在样本结果不完整时继续运行。

**Coalescent.tree**：溯祖流程生成的物种树。

**Concatenation.tree**：串联流程生成的系统树。

## Population 输出

`population` 子命令在已有输出目录下创建 `population/`：

- `sample_manifest.tsv`：原始样本名、TipSeek 内部目录名（包括保留的兼容 GeneMiner2 旧名称）、VCF 样本名、reads 路径和 SE/PE 布局的对应关系。
- `cache/`：成功阶段的依赖与输出校验记录；未完成阶段没有有效完成记录。
- `mapping/resource_budget.tsv`：样本并发数、比对/排序线程预算、排序内存与串行比对模式。
- `reference/population_reference.fasta`：所有样本统一 mapping 使用的公共 UCE 参考。使用 `--population-reference-fasta` 时为复制后的外部参考。
- `reference/population_reference_provenance.tsv`：仅 `pseudoref` 内部构建时，每个 locus 的来源样本、选择策略、候选数、长度及 reads 支持指标。
- `reference/reference_contribution.tsv`：仅 `pseudoref` 内部构建时，每个样本贡献的参考 loci 数及比例，用于检查公共参考是否由少数样本主导。
- `reference/locus_name_map.tsv`：仅 `pseudoref` 内部构建时原始 locus 名和 VCF 安全名称的对应关系。
- `reference/reference_source.tsv`：使用固定外部参考时，记录源文件与复制后的参考路径。
- `mapping/<sample>.bam` 和索引：minibwa 统一 mapping 后经 samtools 处理的 BAM。
- `mapping/mapping_qc.tsv`：每个样本的 mapped/properly-paired reads、mapping rate、覆盖广度和平均深度。
- `variants/cohort.raw.bcf`：联合检测的原始 cohort BCF。
- `variants/cohort.biallelic.snps.vcf.gz`：拆分并保留的双等位 SNP。
- `variants/cohort.genotype_filtered.vcf.gz`：低 DP/GQ 基因型设为缺失后的 VCF。
- `variants/cohort.tagged.vcf.gz`：补充群体统计标签后的 VCF。
- `variants/cohort.filtered.vcf.gz`：经过 QUAL、call rate 和 MAC 过滤的分析起点。
- `variants/variant_qc.tsv`：raw calling、双等位、基因型过滤、标签补充和位点过滤各阶段的位点数与文件路径。
- `structure/all_snps.vcf.gz` 和同名前缀 PLINK/PCA 文件：保留同一 UCE 内多个 SNP 的高敏感度面板。
- `structure/one_snp_per_uce.vcf.gz`、`population.{bed,bim,fam}` 和 `population_pca.*`：每个 UCE 按 call rate、QUAL 和 MAC 选择一个代表 SNP 的主面板。
- `structure/ld_pruned.vcf.gz` 和同名前缀 PLINK/PCA 文件：对全部 SNP 做 LD pruning 的敏感性面板。
- `structure/selected_snps.tsv`：每个 UCE 被选中代表 SNP 的位置和筛选统计。
- `structure/panel_summary.tsv`：三种面板的 SNP 数量、路径和建议用途。
- `structure/admixture/K<K>.log`、`population.<K>.Q` 和 `population.<K>.P`：各 K 的 ADMIXTURE 日志、个体遗传成分和祖先群体等位基因频率。
- `structure/admixture/cv_errors.tsv`：各 K 的交叉验证误差以及最低误差 K 标记。
- `structure/admixture/status.tsv`：ADMIXTURE 的 `complete`、`skipped`、`unavailable` 或 `failed` 状态。

PCA 和 ADMIXTURE 的主解释应优先使用每个 UCE 一个 SNP 的面板，并与 all-SNP 和 LD-pruned PCA 比较。若样本 mapping rate、coverage breadth 明显偏低，应先排查缺失数据；仅在内部构建参考时，才根据 `reference_contribution.tsv` 的参考来源不均衡排查参考偏倚。

PanRefV2还会写入 `reference/panrefv2/`：`index_metadata.tsv`、`recruitment_summary.tsv`、`population_graph.gfa` 和 `locus_summary.tsv`。这些文件记录bait minimizer、read招募、局部图及每个locus的QC；默认只有状态为`pass`的locus进入公共参考。

## 统计输出

`stats` 子命令会从已有输出目录生成类似 HybPiper 的 UCE 恢复统计。

**uce_stats.tsv**：样本级统计表，汇总过滤 reads、成功 loci、低质量 loci、主要失败类型、按参考长度比例统计的恢复数量、rescue 回退数量、总恢复碱基数、contig 长度、reads 支持跨度和 read density。

**uce_locus_stats.tsv**：locus 级统计表，汇总参考长度、样本占有率、恢复长度、reads 支持、侧翼平衡度和候选 contig 数量。

**uce_seq_lengths.tsv**：sample-by-locus contig 长度矩阵，包含根据参考目录计算的 `MeanLength` 行。

**uce_read_counts.tsv**：sample-by-locus 矩阵，记录最佳 contig 的 read count。

**uce_filtered_read_counts.tsv**：sample-by-locus 矩阵，根据 `ref_reads_count_dict.txt` 记录第一轮过滤阶段分配到各 locus 的 reads 数量。

**uce_rescue_stats.tsv**：由已有 `uce_rescue_summary.csv` 转换得到的 rescue 明细表。

**uce_recovery_heatmap.png** 和 **uce_read_counts_heatmap.png**：`stats` 子命令生成的热图；如果环境中没有 `pandas`、`seaborn` 或 `matplotlib`，或使用了 `--stats-no-heatmap`，则不会生成。

## 运行记录与结果验证

`workflow_status.tsv` 记录运行状态和时间。原生 UCE `filter assemble` 在每个样本完成后将记录大小和修改时间的文件清单原子写入 `.tipseek/uce/<generation>/`。保留此目录。根目录的 `workflow_outputs.tsv` 核对样本清单及批次报告。已清理的 filtered 和 filtered_pe 目录、后来添加的普通笔记不影响复用。新增未登记的 results/*.fasta 或已登记结果被改动时拒绝复用。遇到中断或失败，续跑会将未完成的样本移入该批次的 `partial-*` 目录，从过滤开始重算这些样本，并更新全批次汇总。旧版没有样本清单，需在新目录运行。独立运行 stats、consensus、trim、combine 或 tree 的运行记录位于 `.tipseek/workflows/<commands>/`。追加样本后请重新运行需要的下游命令。

原生 UCE `filter assemble` 输出 `sample_summary.tsv`。回收率为接纳位点数除以参考靶标文件数。拒绝数统计有拒绝原因或低质量标记的未接纳位点，near_tie_loci 只统计明确记录的跨靶标近似平分。rescue_net_bp 汇总救援报告中可用的长度差。

加 `--uce-flank-stats` 可生成 `uce_flanks.tsv`。以每个位点选中的探针为基准，记录其在索引中的正反链配对序号。仅当比对覆盖整条探针且一致性至少为 80% 时，才按参考方向统计两侧未对齐的样本碱基，否则为 NA。多探针靶标的统计不代表整个探针集合的外边界。≥100 和 ≥250 bp 的单位是单侧，每个位点最多计两次。bilateral_loci 统计两端均有侧翼的位点。

加 `--workflow-profile` 后，`resource_usage.tsv` 报告本次各样本的累计阶段耗时、子进程 CPU 时间、最高子进程 RSS 和清理后目录字节数。复用样本的时间和内存为 NA。`run_summary.json` 报告执行阶段（不含启动核验及最终报告发布）的耗时、CPU 时间和平均使用核数。max_process_rss_kib 取系统报告的主进程和子进程峰值中的最大值。sampled_tree_peak_rss_kib 是每 200 ms 抽样的进程树 RSS 之和的最大值，可能漏掉短暂峰值或重复计算共享页。两项分别报告，不能互换。

## SCO 独立重建结果

请先保留 `exon_out/gene/`、`exon_out/exon/` 和各样本的 `filtered_pe/`，完成 SCO 重建再清理中间文件。输出目录须位于原分析目录之外且尚不存在。结果写入 `sco/<家族>.fasta`，缺失或无法裁决的位点保留 N。

- `manifest/sco_mode.tsv` 记录模式及是否使用面板和完整文库。`manifest/sco_recovery.tsv` 记录每个样本和家族的有效、缺失及冲突碱基数。
- `sco_copy_qc/` 和 `read_rescue/` 分别记录拷贝竞争与家族读段支持。
- Sensitive 另写 `manifest/library_scan.tsv` 和 `sco_extensions/`。累计新增碱基用 `added_nt`，家族读段总数只计一次。
