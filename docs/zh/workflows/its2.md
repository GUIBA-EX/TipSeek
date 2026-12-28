# 恢复 ITS2 拷贝

[工作流](../index.md) · [English](../../en/workflows/its2.md)

## 输入与依赖

准备双端读段和一个标记 FASTA，按[标记分析](profile.md)配置 `themisto`。根据宿主或共生体选择参考。

## 运行与选项

```bash
cli/tipseek its2 --copy-mode host -f samples.tsv -r markers.fasta -o its2_out -p auto
```

指定 `--copy-mode host` 或 `--copy-mode symbiont` 记录分析对象。可通过 `--profile-decoy` 提供竞争参考。

## 输出与解读

按候选 ID 关联 `marker_profile/its2_candidates.fasta` 和 `its2_candidates.tsv`。其中可同时包含已接受与尚未解决的序列。

## 排查问题

检查诊断位点的读段支持和相位连接。读段支持不能单独确定来源、完整边界或基因组拷贝数。

## 参考资料

[详细方法](../../profiling_ZH.md) · [参数](../../../manual/ZH_CN/command_line.md) · [输出](../../../manual/ZH_CN/output.md) · [引用](../../../CITATION.cff)
