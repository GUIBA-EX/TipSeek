#!/usr/bin/env bash
set -euo pipefail
miniprot=$(command -v "${MINIPROT:-miniprot}" || true)
if [[ -z "$miniprot" || $("$miniprot" --version) != 0.18-r281 ]]; then
    echo "This example requires miniprot 0.18-r281. Set MINIPROT to the executable path." >&2
    exit 1
fi
[[ "$miniprot" = /* ]] || miniprot="$PWD/$miniprot"
source "$(dirname "$0")/../common.sh"
"$cli" exon -f samples.tsv -r references -o "$out/exon" -p 2 --gene-miniprot "$miniprot"
"$cli" sco --run "$out/exon" --panel references -o "$out/standard" -p 2
"$cli" sco --run "$out/exon" --panel references -o "$out/sensitive" -p 2 \
    --sensitive --library libraries.tsv
cat "$out/exon/exon/models/gene_segments.tsv"
check_outputs 12
