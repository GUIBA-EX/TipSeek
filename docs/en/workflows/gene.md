# Recover nuclear gene candidates

[Workflows](../index.md) · [中文](../../zh/workflows/gene.md)

## Inputs and requirements

Supply single-end or paired FASTQ. Each `families/` FASTA represents a gene family and can contain sequences from multiple species. The bundled tools handle recovery.

## Run and options

Try the bundled example first. For the second block, substitute your own paths.

```bash
bash examples/02_Gene/run.sh
```

```bash
cli/tipseek gene -f samples.tsv -r families -o gene_out -p auto
```

After recruitment and refiltering, TipSeek assembles candidates per sample and family. Use `--read-storage tsr` for compact paired reads or keep the default GM2 layout.

## Outputs and interpretation

Start with `gene_out/gene/family_summary.tsv`, then inspect `samples/<sample>/family_calls.tsv` under `gene/`. The demo reports one candidate for `gene1`.

## Troubleshooting

Multiple contigs may represent fragments of one gene. Inspect the candidates and supporting reads before interpreting copy number. For coding sequences, start with [Exon](exon.md), which includes recovery.

## References

[Methods](../../gene_EN.md) · [Options](../../../manual/EN_US/command_line.md) · [Output](../../../manual/EN_US/output.md) · [Citation](../../../CITATION.cff)
