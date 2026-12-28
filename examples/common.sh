# Shared by the three example scripts. Run each workflow in its own new directory.
here=$(cd "$(dirname "$0")" && pwd)
cli=$here/../../cli/tipseek
if [[ ! -x "$cli" ]]; then
    echo "Build TipSeek first or use the extracted Linux package." >&2
    exit 1
fi
if (( $# > 1 )); then
    echo "Usage: bash $0 [NEW_OUTPUT_DIRECTORY]" >&2
    exit 2
fi
if (( $# == 1 )); then
    mkdir -- "$1"
    out=$(cd "$1" && pwd)
else
    out=$(mktemp -d "$PWD/tipseek-demo.XXXXXXXX")
fi
echo "Output: $out"
cd "$here"
check_outputs() {
    local file count=0
    while IFS= read -r -d '' file; do
        cmp "$file" "$out/${file#expected/}"
        count=$((count + 1))
    done < <(find expected -type f ! -name '.DS_Store' -print0)
    [[ "$count" -eq "$1" ]] || { echo "Incomplete expected outputs" >&2; exit 1; }
    echo "PASS: $count files match expected/ byte for byte."
}
