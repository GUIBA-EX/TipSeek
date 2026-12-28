# 重建单拷贝直系同源基因

[工作流](../index.md) · [English](../../en/workflows/sco.md)

## 输入与依赖

保留完整的 [Exon 结果](exon.md)，包括 `gene/`、`exon/` 及样本读段目录。将新输出放在原结果目录之外。Sensitive 需要[带表头的文库表](../../../examples/03_Exon_SCO/libraries.tsv)，样本名须与 `1_Demo` 等目录名完全一致。相对路径以该表所在目录为基准。

## 运行与选项

先运行随附示例，再将下方路径替换为自己的输入。

```bash
bash examples/03_Exon_SCO/run.sh
```

```bash
cli/tipseek sco --run exon_out --panel families -o standard -p auto
cli/tipseek sco --run exon_out --panel families -o sensitive -p auto \
  --sensitive --library libraries.tsv
```

Standard 复用家族读段和已有注释，Sensitive 还会扫描双端文库。对比两种模式时使用相同的 `--panel`。两者均可读取独立文件或 TSA。

## 输出与解读

对照两个目录下的 `manifest/sco_recovery.tsv` 和 `sco/<family>.fasta`。示例中两种模式均得到 900 个有证据的碱基。缺失或冲突位置可保留为 `N`。

## 排查问题

接受新增碱基前查看 `sco_copy_qc/`、`sco_masks/` 和 `read_rescue/`。序列变长本身不能证明直系同源关系。Sensitive 找不到文库时先核对样本名。

## 参考资料

[详细方法](../../exon_ZH.md#sco) · [参数](../../../manual/ZH_CN/command_line.md) · [输出](../../../manual/ZH_CN/output.md) · [引用](../../../CITATION.cff)
