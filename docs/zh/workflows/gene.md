# 恢复核基因候选序列

[工作流](../index.md) · [English](../../en/workflows/gene.md)

## 输入与依赖

使用单端或双端 FASTQ。`families/` 中每个 FASTA 表示一个家族，可包含多个物种。随包工具即可完成恢复。

## 运行与选项

先运行随附示例，再将下方路径替换为自己的输入。

```bash
bash examples/02_Gene/run.sh
```

```bash
cli/tipseek gene -f samples.tsv -r families -o gene_out -p auto
```

读段招募与二次过滤后，程序按样本和家族组装候选。双端数据可用 `--read-storage tsr` 紧凑存储，默认保留 GM2 格式。

## 输出与解读

先读 `gene_out/gene/family_summary.tsv`，再查 `gene/` 下的 `samples/<sample>/family_calls.tsv`。示例中 `gene1` 得到一条候选。

## 排查问题

多个片段可能来自同一基因。判定拷贝数前需核对候选和支持读段。需要编码序列时可直接运行包含基因恢复步骤的 [Exon](exon.md)。

## 参考资料

[详细方法](../../gene_ZH.md) · [参数](../../../manual/ZH_CN/command_line.md) · [输出](../../../manual/ZH_CN/output.md) · [引用](../../../CITATION.cff)
