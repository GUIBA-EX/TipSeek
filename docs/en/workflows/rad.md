# Extend a RAD matrix with WGS samples

[Workflows](../index.md) · [中文](../../zh/workflows/rad.md)

## Inputs and requirements

Use an existing ipyrad `.loci` matrix and a table of additional WGS samples. Keep the source matrix for comparison.

## Run and options

```bash
cli/tipseek rad-probe --ipyrad-loci assembly.loci -o rad_probe
cli/tipseek rad --rad-probe rad_probe/rad_reference -f wgs_samples.tsv -o rad_out -p auto
cli/tipseek rad-validate --rad-probe rad_probe/rad_reference \
  --rad-recovery rad_out/rad_recovery -o rad_validate_out
```

Build the probe once with `rad-probe`. Recover both arms independently with `rad`, then pass the same probe and the recovery directory to `rad-validate`.

## Outputs and interpretation

Check `rad_out/rad_matrix/rad_sample_locus.tsv` for joint recovery. Inspect `rad_validate_out/rad_validated/rad_validation.tsv` before using the strict arms.

## Troubleshooting

If a locus disappears during validation, check each arm separately. Retain single-arm evidence outside the strict two-arm matrix.

## References

[Methods](../../rad_EN.md) · [Options](../../../manual/EN_US/command_line.md) · [Output](../../../manual/EN_US/output.md) · [Citation](../../../CITATION.cff)
