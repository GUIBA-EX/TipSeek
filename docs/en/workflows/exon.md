# Annotate exons and introns

[Workflows](../index.md) · [中文](../../zh/workflows/exon.md)

## Inputs and requirements

Prepare one coding nucleotide FASTA per family. Install miniprot 0.18-r281 for the example and the bundled batch helpers. For references with introns, provide matching `.faa` files with `--proteins DIR`.

## Run and options

Try the bundled example first. For the second block, substitute your own paths.

```bash
bash examples/03_Exon_SCO/run.sh
```

```bash
cli/tipseek exon -f samples.tsv -r families -o exon_out -p auto
```

Exon runs gene recovery and then annotates the candidates. `--annotation-storage tsa` packs raw alignments and GFF3 by family. Keep the default separate files to inspect the example directly.

## Outputs and interpretation

Under `exon_out/exon/`, compare `models/gene_models.tsv` with `models/gene_segments.tsv`, `cds/` and `proteins/`. The example contains two 450 bp coding exons separated by one 100 bp intron.

## Troubleshooting

Check strand, phase, internal stops and frameshifts. If reference translation is ambiguous, inspect `manifest/reference_translation.tsv`. Keep the complete run for [SCO reconstruction](sco.md).

## References

[Methods](../../exon_EN.md) · [Options](../../../manual/EN_US/command_line.md) · [Output](../../../manual/EN_US/output.md) · [Citation](../../../CITATION.cff)
