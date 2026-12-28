# Reconstruct single-copy orthologs

[Workflows](../index.md) · [中文](../../zh/workflows/sco.md)

## Inputs and requirements

Start with an intact [Exon run](exon.md), including `gene/`, `exon/` and the sample read stores. Use a fresh destination outside that run. Sensitive requires a [headered library table](../../../examples/03_Exon_SCO/libraries.tsv) with exact sample directory names, such as `1_Demo`. Relative read paths resolve from this table.

## Run and options

Try the bundled example first. For the second block, substitute your own paths.

```bash
bash examples/03_Exon_SCO/run.sh
```

```bash
cli/tipseek sco --run exon_out --panel families -o standard -p auto
cli/tipseek sco --run exon_out --panel families -o sensitive -p auto \
  --sensitive --library libraries.tsv
```

Standard reuses family reads and annotations. Sensitive also scans the paired library. Use the same `--panel` for comparisons. Both modes accept separate files or TSA.

## Outputs and interpretation

Compare `manifest/sco_recovery.tsv` and `sco/<family>.fasta` in both destinations. The example recovers 900 observed nucleotides in each mode. Missing or conflicting positions can remain as `N`.

## Troubleshooting

Check `sco_copy_qc/`, `sco_masks/` and `read_rescue/` before accepting extra bases. A longer reconstruction alone cannot establish orthology. Recheck sample names if Sensitive cannot match a library.

## References

[Methods](../../exon_EN.md#sco) · [Options](../../../manual/EN_US/command_line.md) · [Output](../../../manual/EN_US/output.md) · [Citation](../../../CITATION.cff)
