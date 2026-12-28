# 分析 UCE 群体数据

[工作流](../index.md) · [English](../../en/workflows/population.md)

## 输入与依赖

准备多个二倍体样本的完整 [UCE 结果](uce.md)及原始读段。安装 minibwa、samtools、bcftools 和 PLINK 1.9。ADMIXTURE 可选。

## 运行与选项

```bash
cli/tipseek population -f samples.tsv -r probes -o uce_out --assembly-mode uce --engine pseudoref -p auto
```

`-o` 指向已有 UCE 工程。`--engine pseudoref` 从已接受的重叠群构建群体参考，再统一比对并联合检测变异。

## 输出与解读

解释 PCA 前先检查 `uce_out/population/` 下的 `mapping/mapping_qc.tsv` 和 `variants/cohort.filtered.vcf.gz`。

## 排查问题

若样本比对率低，比较覆盖广度、基因型缺失和各样本对参考的贡献。确认原 UCE 序列及样本顺序完整。

## 参考资料

[详细方法](../../population_ZH.md) · [参数](../../../manual/ZH_CN/command_line.md) · [输出](../../../manual/ZH_CN/output.md) · [引用](../../../CITATION.cff)
