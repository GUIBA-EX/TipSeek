# 常见问题

[English](../en/troubleshooting.md) · [工作流](index.md) · [安装](installation.md)

| 现象 | 优先检查 |
|---|---|
| 找不到 `cli/tipseek` | 从解压目录运行或先完成源码构建，保留符号链接和 `cli/bin/` |
| 缺少 `GLIBC_2.39` | 在当前系统从源码构建 |
| 找不到读段文件 | 普通样本表的相对路径基于启动目录。切换目录时建议使用绝对路径。Sensitive 文库表的相对路径基于表所在目录 |
| 首个样本读取失败 | UCE、Gene 和 Exon 样本表无表头。UCE 的 R1 和 R2 必须为不同文件。[Sensitive 文库表](../../examples/03_Exon_SCO/libraries.tsv)有表头 |
| 批处理未启用 | 用 `miniprot --version` 确认 0.18-r281，保留 `optional/` 与 `cli/` 的相对位置，取消设置 `TIPSEEK_MINIPROT_BATCH`。参阅[回退说明](../exon_ZH.md#可选的-miniprot-批处理) |
| SCO 有缺失或冲突 | 对照 `manifest/sco_recovery.tsv`、`sco_masks/` 和 `sco_copy_qc/`。两种模式完成前保留原始读段 |
| 运行中断 | 检查 `workflow_status.tsv`。原生 UCE 提取可用原命令加 `--resume` 续跑，保持样本表路径与原有行顺序不变。详见[输出核对](../../manual/ZH_CN/output.md) |

清理前可在支持的工作流中用 `--cleanup-intermediates --cleanup-dry-run` 预览。反馈问题时请附 `cli/tipseek --version --verbose`、运行命令、报错和可共享的最小输入。先去除私人路径和样本标识。
