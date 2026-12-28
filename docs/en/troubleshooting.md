# Troubleshooting

[中文](../zh/troubleshooting.md) · [Workflows](index.md) · [Installation](installation.md)

| Symptom | First check |
|---|---|
| `cli/tipseek` is missing | Run from the extracted directory or finish the source build. Preserve the symlink and `cli/bin/` |
| `GLIBC_2.39` is missing | Build from source on that system |
| A read path cannot be found | Sample tables use the launch directory for relative paths. Use absolute paths when moving between directories. Sensitive library paths are relative to the library table |
| The first sample fails | UCE, Gene and Exon tables have no header. UCE requires different R1 and R2 files. The [Sensitive table](../../examples/03_Exon_SCO/libraries.tsv) has a header |
| Batch annotation is unavailable | Run `miniprot --version`. Verify 0.18-r281, keep `optional/` and `cli/` together and unset `TIPSEEK_MINIPROT_BATCH`. See [batch fallback](../exon_EN.md#optional-miniprot-batching) |
| SCO has gaps or conflicts | Compare `manifest/sco_recovery.tsv`, `sco_masks/` and `sco_copy_qc/`. Keep the original reads until both modes finish |
| A run failed partway | Inspect `workflow_status.tsv`. For native UCE extraction, repeat the original command with `--resume` and keep the sample table path and existing row order. Check [output verification](../../manual/EN_US/output.md#run-records-and-output-verification) |

Before cleaning intermediates, use `--cleanup-intermediates --cleanup-dry-run` on workflows that support it. To report an issue, include `cli/tipseek --version --verbose`, the command, the error and the smallest reproducible input you can share. Remove private paths and sample identifiers.
