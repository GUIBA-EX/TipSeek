# Assemble an animal mitogenome

[Workflows](../index.md) · [中文](../../zh/workflows/mito.md)

## Inputs and requirements

Use reads and an annotated GenBank reference for an animal with a single circular mitochondrial chromosome. The packaged assembler expects broadly conserved gene order.

## Run and options

```bash
cli/tipseek mito -f samples.tsv -r mitochondrial_reference.gb -o mito_out
```

TipSeek recruits reads and tests possible joins. Leave adaptive stopping enabled initially. `--no-mito-adaptive-stop` selects one-pass filtering.

## Outputs and interpretation

Read `<sample>/mito/mitochondrial_assembly_summary.tsv` under `mito_out/`. Check the structural status and `resolution_reason` before using the standardized circle.

## Troubleshooting

A run can retain a partial sequence and exit with an error. Inspect junction evidence in `mitochondrial_evidence.json` before retrying. Retain the intermediate reads until the structure is resolved.

## References

[Methods](../../mitochondria_EN.md) · [Options](../../../manual/EN_US/command_line.md) · [Output](../../../manual/EN_US/output.md) · [Citation](../../../CITATION.cff)
