# 恢复 UCE 及侧翼序列

[工作流](../index.md) · [English](../../en/workflows/uce.md)

## 输入与依赖

准备两个不同的双端 FASTQ 文件，每个靶标在 `probes/` 中对应一个核酸 FASTA。提取阶段使用随包工具，示例止于组装与统计。

## 运行与选项

先运行随附示例，再将下方路径替换为自己的输入。

```bash
bash examples/01_UCE/run.sh
```

```bash
cli/tipseek uce -f samples.tsv -r probes -o uce_out -p auto --flank-stats
```

程序招募读段、按位点组装，默认尝试读段补回。`--flank-stats` 按选中的探针统计侧翼长度。可用 `--workflow-profile` 记录资源用量。

## 输出与解读

先读 `uce_out/sample_summary.tsv`。回收率的分母是参考靶标数。`uce_flanks.tsv` 的左右方向以参考链为准。示例分别得到 171 和 161 bp。

## 排查问题

若回收率低，检查样本目录 `uce_assembly_summary.csv` 的拒绝原因和近似并列候选。区分位点未回收与侧翼偏短。合并位点与建树见[命令行手册](../../../manual/ZH_CN/command_line.md)。

## 参考资料

[详细方法](../../assembler_ZH.md) · [参数](../../../manual/ZH_CN/command_line.md) · [输出](../../../manual/ZH_CN/output.md) · [引用](../../../CITATION.cff)
