# 向 RAD 矩阵补充 WGS 样本

[工作流](../index.md) · [English](../../en/workflows/rad.md)

## 输入与依赖

准备已有的 ipyrad `.loci` 矩阵和新增 WGS 样本表。保留原始矩阵以供比对。

## 运行与选项

```bash
cli/tipseek rad-probe --ipyrad-loci assembly.loci -o rad_probe
cli/tipseek rad --rad-probe rad_probe/rad_reference -f wgs_samples.tsv -o rad_out -p auto
cli/tipseek rad-validate --rad-probe rad_probe/rad_reference \
  --rad-recovery rad_out/rad_recovery -o rad_validate_out
```

用 `rad-probe` 建立探针，再用 `rad` 独立恢复双臂。向 `rad-validate` 提供相同的探针和恢复目录。

## 输出与解读

在 `rad_out/rad_matrix/rad_sample_locus.tsv` 核对双臂恢复状态。使用严格矩阵前查看 `rad_validate_out/rad_validated/rad_validation.tsv`。

## 排查问题

若位点在验证后消失，分别检查两臂。单臂证据可单独保留，不能计入严格双臂矩阵。

## 参考资料

[详细方法](../../rad_CN.md) · [参数](../../../manual/ZH_CN/command_line.md) · [输出](../../../manual/ZH_CN/output.md) · [引用](../../../CITATION.cff)
