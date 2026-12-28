#!/usr/bin/env bash
set -euo pipefail
source "$(dirname "$0")/../common.sh"
"$cli" gene -f samples.tsv -r references -o "$out/gene" -p 2
cat "$out/gene/gene/family_summary.tsv"
check_outputs 4
