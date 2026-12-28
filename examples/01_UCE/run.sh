#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "$0")/../common.sh"
"$cli" uce -f samples.tsv -r references -o "$out/uce" -p 2 --flank-stats
cat "$out/uce/uce_flanks.tsv"
check_outputs 3
