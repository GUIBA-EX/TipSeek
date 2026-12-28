# 统计标记序列支持度

[工作流](../index.md) · [English](../../en/workflows/profile.md)

## 输入与依赖

准备样本读段和一个参考 ID 互异的标记 FASTA。确保 PATH 中有 `themisto`。ID 截至首个空白字符。

## 运行与选项

```bash
cli/tipseek profile -f samples.tsv -r markers.fasta -o profile_out -p auto
```

招募后进行伪比对，无需组装。用 `--profile-group-map` 标注分组，用 `--profile-decoy` 检查竞争参考。

## 输出与解读

逐样本查看 `marker_profile/marker_reference_support.tsv`，对照所有兼容查询的计数和按兼容参考数分摊的计数。

## 排查问题

若支持度分散，检查 `marker_query_sources.tsv` 和参考集。共享读段证据不能单独确定物种。

## 参考资料

[详细方法](../../profiling_ZH.md) · [参数](../../../manual/ZH_CN/command_line.md) · [输出](../../../manual/ZH_CN/output.md) · [引用](../../../CITATION.cff)
