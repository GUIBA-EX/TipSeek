# Profile-guided builds

Run the following from the repository root. Use the pinned Rust toolchain and its matching LLVM tools. Profiles describe one workload on one target. Keep independent samples for timing and validation.

```bash
rustup component add llvm-tools-preview
scripts/build_pgo.sh MainFilterNew -- bash train.sh
```

The script builds the named Cargo binaries with instrumentation, runs the supplied command from the repository root, merges the profiles and rebuilds with profile feedback. Its last line gives the output directory under `target/pgo/run.*/`. Each run has its own profile and target directory. It leaves `cli/` and the ordinary release build untouched. Set `LLVM_PROFDATA` to the absolute path of a matching executable if the toolchain component is installed separately.

## Gene and Exon assembly

Use a separate training sample that has already completed Refilter. Set `PANEL` to the matching FASTA reference directory and `SAMPLE` to the sample directory containing `filtered/`. For TSR, retain both `filtered/reads.keep` and `filtered_pe/reads.tsr`. Per-family FASTQ or FASTA files in `filtered/` are also supported.

```bash
scripts/build_pgo.sh main_assembler_original -- \
  python3 scripts/train_assembler_pgo.py "$PANEL" "$SAMPLE" --mode exon
```

The trainer uses a temporary output directory, so existing results cannot cause loci to be skipped. It runs one process with automatic k selection, bounds 21 and 51, and the Exon exhaustive seed option. Use `--mode gene` for the bounded reference-guided search. Adjust `--k-min` and `--k-max` for a different training workload. A run with no contigs fails the build. The trainer prints no sample sequences.

The resulting binary is named `main_assembler_original`. To test through the CLI, copy a built `cli/bin/` directory to a temporary directory, replace only `main_assembler-original-rust` in that copy, and point `GM2_COMPONENT_DIR` at the copy for that invocation. Compare against an ordinary release on independent input. The dedicated UCE assembler is a separate binary.

## MainFilter training

Save the following as `train.sh`. Export `PANEL`, `R1` and `R2` with paths to a representative panel and a paired FASTQ training sample. Use the same k, step size and read storage as the intended workload.

```bash
set -eu
output=$(mktemp -d)
"$TIPSEEK_PGO_BIN/MainFilterNew" -r "$PANEL" -kf 21 -s 4 -m 5 \
    -lkd "$output/panel.dict" -q1 "$R1" -q2 "$R2" -o "$output" -subdir filtered_pe --read-storage tsr
```

To train more than one executable, pass their Cargo names before `--`. For example, use `MainFilterNew main_assembler_original uce_filter gene_workflow`. The trainer must exercise each selected binary from `$TIPSEEK_PGO_BIN`. Use representative assembly, UCE and SCO inputs and the normal worker counts. Only the instrumented Rust binaries contribute profiles. External programs such as miniprot have separate builds.

Compare an ordinary release and the profiled build on held-out reads. Alternate execution order and keep dictionary reuse and gzip backends identical. Verify the output bytes before comparing timing and memory. Publish a profiled build only after checking other panels and processor families.

See the [Rust PGO guide](https://doc.rust-lang.org/rustc/profile-guided-optimization.html).
