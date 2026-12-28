# 组装动物线粒体基因组

[工作流](../index.md) · [English](../../en/workflows/mito.md)

## 输入与依赖

准备样本读段和带注释的 GenBank 参考。随包组装器适用于单一环状线粒体染色体、基因顺序大体保守的动物。

## 运行与选项

```bash
cli/tipseek mito -f samples.tsv -r mitochondrial_reference.gb -o mito_out
```

程序招募读段并评估连接证据。首次运行建议保留自适应停止。`--no-mito-adaptive-stop` 可切换为单次过滤。

## 输出与解读

查看 `mito_out/` 下的 `<sample>/mito/mitochondrial_assembly_summary.tsv`。使用标准化环状序列前，先核对结构状态与 `resolution_reason`。

## 排查问题

程序可能保留部分序列并返回错误。重试前请查阅 `mitochondrial_evidence.json` 中的连接证据，在确认结构前保留中间读段。

## 参考资料

[详细方法](../../mitochondria_CN.md) · [参数](../../../manual/ZH_CN/command_line.md) · [输出](../../../manual/ZH_CN/output.md) · [引用](../../../CITATION.cff)
