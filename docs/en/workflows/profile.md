# Measure marker support

[Workflows](../index.md) · [中文](../../zh/workflows/profile.md)

## Inputs and requirements

Prepare sample reads and one marker FASTA with distinct reference IDs. Install `themisto` on PATH. IDs end at the first whitespace.

## Run and options

```bash
cli/tipseek profile -f samples.tsv -r markers.fasta -o profile_out -p auto
```

Recruited reads are pseudoaligned without assembly. Supply `--profile-group-map` to label groups or `--profile-decoy` to test competing references.

## Outputs and interpretation

Read `marker_profile/marker_reference_support.tsv` per sample. Compare all compatible queries with the fractional count shared across compatible references.

## Troubleshooting

If support is diffuse, inspect `marker_query_sources.tsv` and the reference panel. Shared evidence alone cannot identify a species.

## References

[Methods](../../profiling_EN.md) · [Options](../../../manual/EN_US/command_line.md) · [Output](../../../manual/EN_US/output.md) · [Citation](../../../CITATION.cff)
