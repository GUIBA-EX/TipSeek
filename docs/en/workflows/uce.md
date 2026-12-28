# Recover UCEs and their flanks

[Workflows](../index.md) · [中文](../../zh/workflows/uce.md)

## Inputs and requirements

Use separate paired FASTQs and one nucleotide FASTA per target in `probes/`. Extraction uses the bundled tools. The example stops before alignment and tree inference.

## Run and options

Try the bundled example first. For the second block, substitute your own paths.

```bash
bash examples/01_UCE/run.sh
```

```bash
cli/tipseek uce -f samples.tsv -r probes -o uce_out -p auto --flank-stats
```

TipSeek recruits reads, assembles each locus and attempts read rescue by default. `--flank-stats` measures flanks against the selected probe. Add `--workflow-profile` to record resources.

## Outputs and interpretation

Open `uce_out/sample_summary.tsv` first. Recovery uses the number of reference targets as the denominator. In `uce_flanks.tsv`, left and right are measured relative to the reference strand. The demo recovers 171 and 161 bp.

## Troubleshooting

If recovery is low, check `uce_assembly_summary.csv` in each sample for rejections and near ties. Distinguish absent loci from short flanks. To combine loci and infer a tree, see the [full UCE workflow](../../../manual/EN_US/command_line.md#41-uce).

## References

[Methods](../../assembler_EN.md) · [Options](../../../manual/EN_US/command_line.md) · [Output](../../../manual/EN_US/output.md) · [Citation](../../../CITATION.cff)
