# 分析重复序列

[工作流](../index.md) · [English](../../en/workflows/te.md)

## 输入与依赖

使用浅层基因组或 WGS 读段。制表符分隔的样本表含表头 `taxon_id`、`sample_id`、`read1` 及可选的 `read2`。已分类的重复序列库可选。

## 运行与选项

```bash
cli/tipseek te -f te_samples.tsv -o te_out -p auto
```

程序汇总重复序列证据并量化读段支持。存在合适的人工整理库时，可用 `--te-library library.fa` 指定。

## 输出与解读

对照 `03_annotate/annotation_evidence.tsv` 与 `04_quantify/repeat_signal.tsv`。`signal_rpm` 表示相对读段信号。

## 排查问题

未分类序列可能缺少近缘库记录。靶向捕获存在偏差，不能用脱靶读段估算基因组占比或插入次数。

## 参考资料

[详细方法](../../te_ZH.md) · [参数](../../../manual/ZH_CN/command_line.md) · [输出](../../../manual/ZH_CN/output.md) · [引用](../../../CITATION.cff)
