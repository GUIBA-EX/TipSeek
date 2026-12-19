#!/usr/bin/env bash
# Build selected Rust executables with native, workload-specific LLVM profiles.
# The training command receives their directory in TIPSEEK_PGO_BIN.
set -euo pipefail
bins=()
while [[ $# -gt 0 && $1 != -- ]]; do
    bins+=(--bin "$1")
    shift
done
if [[ ${#bins[@]} == 0 || $# -lt 2 ]]; then
    echo "Usage: $0 BIN [BIN ...] -- TRAINER [ARGS ...]" >&2
    exit 2
fi
shift
root=$(cd "$(dirname "$0")/.." && pwd)
cd "$root"
host=$(rustc -vV | awk '/^host:/ {print $2}')
sysroot=$(rustc --print sysroot)
profdata=${LLVM_PROFDATA:-"$sysroot/lib/rustlib/$host/bin/llvm-profdata"}
if [[ ! -x $profdata ]]; then
    echo "Install llvm-tools-preview for the active Rust toolchain or set LLVM_PROFDATA." >&2
    exit 1
fi
if [[ -n ${CARGO_ENCODED_RUSTFLAGS:-} ]]; then
    echo "Unset CARGO_ENCODED_RUSTFLAGS so rustc receives the PGO flags." >&2
    exit 1
fi
# Never mix profiles across workloads or replace ordinary release binaries.
mkdir -p "$root/target/pgo"
work=$(mktemp -d "$root/target/pgo/run.XXXXXXXX")
mkdir "$work/raw"
build=(cargo build --locked --release --target "$host" --target-dir "$work" "${bins[@]}")
RUSTFLAGS="${RUSTFLAGS:-} -Cprofile-generate=$work/raw" "${build[@]}"
bin="$work/$host/release"
TIPSEEK_PGO_BIN="$bin" LLVM_PROFILE_FILE="$work/raw/%m-%p.profraw" "$@"
shopt -s nullglob
profiles=("$work/raw/"*.profraw)
if [[ ${#profiles[@]} == 0 ]]; then
    echo "Training produced no profiles. Run the binaries in TIPSEEK_PGO_BIN." >&2
    exit 1
fi
LD_LIBRARY_PATH="$sysroot/lib:${LD_LIBRARY_PATH:-}" "$profdata" merge -o "$work/merged.profdata" "${profiles[@]}"
RUSTFLAGS="${RUSTFLAGS:-} -Cprofile-use=$work/merged.profdata" "${build[@]}"
printf '%s\n' "$bin"
