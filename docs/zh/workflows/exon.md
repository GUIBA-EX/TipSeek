# 注释外显子与内含子

[工作流](../index.md) · [English](../../en/workflows/exon.md)

## 输入与依赖

每个家族准备一个编码核酸 FASTA。示例与预编译批处理组件使用 miniprot 0.18-r281。参考含内含子时，用 `--proteins DIR` 提供同名 `.faa` 文件。

## 运行与选项

先运行随附示例，再将下方路径替换为自己的输入。

```bash
bash examples/03_Exon_SCO/run.sh
```

```bash
cli/tipseek exon -f samples.tsv -r families -o exon_out -p auto
```

Exon 先恢复核基因，再逐候选注释。`--annotation-storage tsa` 可按家族打包原始比对和 GFF3。示例使用默认的独立文件，方便直接查看。

## 输出与解读

在 `exon_out/exon/` 下对照 `models/gene_models.tsv`、`models/gene_segments.tsv`、`cds/` 和 `proteins/`。示例的两个 450 bp 编码外显子间有一个 100 bp 内含子。

## 排查问题

检查链方向、相位、内部终止和移码。参考翻译不确定时查看 `manifest/reference_translation.tsv`。请保留整个运行目录供 [SCO 重建](sco.md) 使用。

## 参考资料

[详细方法](../../exon_ZH.md) · [参数](../../../manual/ZH_CN/command_line.md) · [输出](../../../manual/ZH_CN/output.md) · [引用](../../../CITATION.cff)
