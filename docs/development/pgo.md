# Profile-guided builds

Run the following from the repository root. Use the pinned Rust toolchain and its matching LLVM tools. Profiles describe one workload on one target. Keep independent samples for timing and validation.

```bash
rustup component add llvm-tools-preview
scripts/build_pgo.sh MainFilterNew -- bash train.sh
```

The script builds the named Cargo binaries with instrumentation, runs the supplied command from the repository root, merges the profiles and rebuilds with profile feedback. Its last line gives the output directory under `target/pgo/run.*/`. Each run has its own profile and target directory. It leaves `cli/` and the ordinary release build untouched. Set `LLVM_PROFDATA` to the absolute path of a matching executable if the toolchain component is installed separately.

## Example training command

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
