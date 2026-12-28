# Analyze a UCE cohort

[Workflows](../index.md) · [中文](../../zh/workflows/population.md)

## Inputs and requirements

Start with multiple diploid samples from a completed [UCE run](uce.md) and the original reads. Install minibwa, samtools, bcftools and PLINK 1.9. ADMIXTURE is optional.

## Run and options

```bash
cli/tipseek population -f samples.tsv -r probes -o uce_out --assembly-mode uce --engine pseudoref -p auto
```

Point `-o` at the existing UCE project. `--engine pseudoref` builds a cohort reference from accepted contigs for mapping and joint variant calling.

## Outputs and interpretation

In `uce_out/population/`, inspect `mapping/mapping_qc.tsv` and `variants/cohort.filtered.vcf.gz` before interpreting the PCA.

## Troubleshooting

If a sample maps poorly, compare coverage breadth, missing genotypes and the reference contribution of each sample. Confirm the original UCE contigs and sample order are intact.

## References

[Methods](../../population_EN.md) · [Options](../../../manual/EN_US/command_line.md) · [Output](../../../manual/EN_US/output.md) · [Citation](../../../CITATION.cff)
