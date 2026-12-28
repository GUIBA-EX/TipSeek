# Recover ITS2 copies

[Workflows](../index.md) · [中文](../../zh/workflows/its2.md)

## Inputs and requirements

Use paired reads, one marker FASTA and `themisto` as in [profiling](profile.md). Choose references for the intended host or symbiont.

## Run and options

```bash
cli/tipseek its2 --copy-mode host -f samples.tsv -r markers.fasta -o its2_out -p auto
```

Set `--copy-mode host` or `--copy-mode symbiont`. The mode records the intended interpretation. Add competing references with `--profile-decoy` if available.

## Outputs and interpretation

Match candidate IDs in `marker_profile/its2_candidates.fasta` and `its2_candidates.tsv`. Both accepted and unresolved sequences may appear.

## Troubleshooting

Check diagnostic read support and phase links. A supported sequence does not establish its origin, complete boundaries or genomic copy number.

## References

[Methods](../../profiling_EN.md) · [Options](../../../manual/EN_US/command_line.md) · [Output](../../../manual/EN_US/output.md) · [Citation](../../../CITATION.cff)
