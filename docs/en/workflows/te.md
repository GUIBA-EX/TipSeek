# Analyze repetitive DNA

[Workflows](../index.md) · [中文](../../zh/workflows/te.md)

## Inputs and requirements

Use genome-skimming or WGS reads with a tab-separated table headed `taxon_id`, `sample_id`, `read1` and optional `read2`. A preclassified library is optional.

## Run and options

```bash
cli/tipseek te -f te_samples.tsv -o te_out -p auto
```

The workflow groups repeat evidence and measures read support. Add `--te-library library.fa` for a suitable curated library.

## Outputs and interpretation

Compare `03_annotate/annotation_evidence.tsv` with `04_quantify/repeat_signal.tsv`. Interpret `signal_rpm` as relative read signal.

## Troubleshooting

Unclassified repeats may lack a close library entry. Capture reads are biased, so do not infer genome fractions or insertion counts from off-target reads.

## References

[Methods](../../te_EN.md) · [Options](../../../manual/EN_US/command_line.md) · [Output](../../../manual/EN_US/output.md) · [Citation](../../../CITATION.cff)
