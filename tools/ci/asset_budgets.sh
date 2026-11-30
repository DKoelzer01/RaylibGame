#!/bin/bash
# (#2453) Art asset budgets, static check 12. Reads the git tree only (git ls-tree / cat-file): no checkout, no
# `git lfs` and no LFS download, so it costs none of the LFS bandwidth quota.
#
#   tools/ci/asset_budgets.sh [BASE]     run from anywhere inside the repo; checks HEAD, BASE adds the size change
#
# Rules (budgets in tools/ci/asset_budgets.txt, GUESSes until the style test #2452):
#   - A file with an LFS extension (.glb) is committed as an LFS pointer. A raw binary means git-lfs was not installed
#     when it was committed: an error (the bytes would sit in git history for ever).
#   - The size the pointer records is within its extension's budget: else an error.
#   - No .blend in the repo: Blender sources live on the deweyserver share (docs/art/assets.md): an error.
#   - Every assets/models/<pack>/ that holds a .glb has a LICENSE.txt (in-house, or source + licence + author): else an
#     error.
# Prints ::error lines, then "assets: ..." (models, LFS bytes, total assets/ bytes, change against BASE). Exit 1 on error.
set -uo pipefail
export LC_ALL=C
cd "$(git rev-parse --show-toplevel)" || exit 1
BASE="${1:-}"
BUDGETS=tools/ci/asset_budgets.txt
[ -f "$BUDGETS" ] || { echo "assets: no $BUDGETS, check skipped"; exit 0; }

# tree_sizes <rev>: "<path>\t<bytes>" for every file under assets/, LFS pointers resolved to the size they record
# A third field says whether the blob is an LFS pointer (1) or not (0). One git ls-tree and one git cat-file --batch for
# all the small blobs (#2669: a process per file took minutes on Windows, where every process start is slow).
tree_sizes() {
    local lst ptr
    lst="$(mktemp)"; ptr="$(mktemp)"
    git ls-tree -r -l "$1" -- assets 2>/dev/null > "$lst"
    awk -F'\t' '{ n = split($1, m, " "); if (m[4] + 0 < 200 && m[4] != "-") print m[3] }' "$lst" | git cat-file --batch > "$ptr" 2>/dev/null
    # ptr: "<sha> blob <bytes>" then the content; a pointer is "version https://git-lfs.github.com/spec/v1", "oid ...", "size N"
    awk -F'\t' -v ptrf="$ptr" '
        BEGIN {
            while ((getline l < ptrf) > 0) {
                sub(/\r$/, "", l)
                if (l ~ /^[0-9a-f]+ blob [0-9]+$/) { split(l, h, " "); cur = h[1]; first = 1; continue }
                if (first) { first = 0; if (l == "version https://git-lfs.github.com/spec/v1") isptr[cur] = 1; continue }
                if (isptr[cur] && l ~ /^size [0-9]+$/) { split(l, z, " "); lfs[cur] = z[2] }
            }
        }
        { split($1, m, " "); sha = m[3]; size = m[4]; if (sha in lfs) size = lfs[sha]
          printf "%s\t%s\t%d\n", $2, size, (sha in isptr) ? 1 : 0 }' "$lst"
    rm -f "$lst" "$ptr"
}

bad=0
err() { printf '::error file=%s,line=1::%s (#2453, docs/art/assets.md)\n' "$1" "$2"; bad=$((bad + 1)); }

declare -A budget
while read -r ext bytes _; do
    case "$ext" in ''|\#*) continue ;; esac
    budget[$ext]="$bytes"
done < <(tr -d '\r' < "$BUDGETS")

licenses=$'\n'"$(git ls-tree -r --name-only HEAD -- assets | grep '/LICENSE.txt$')"$'\n'
models=0; lfs_bytes=0
while IFS=$'\t' read -r path size isptr; do
    ext="${path##*.}"; ext="${ext,,}"
    [ -n "${budget[$ext]:-}" ] || continue
    models=$((models + 1))
    if [ "$isptr" != 1 ]; then
        err "$path" "$path is committed as a raw binary, not an LFS pointer: install git-lfs (git lfs install), then git rm --cached and add it again"
    fi
    lfs_bytes=$((lfs_bytes + size))
    if [ "$size" -gt "${budget[$ext]}" ]; then
        err "$path" "$path is $((size / 1024)) KB, over the .$ext budget of $((budget[$ext] / 1024)) KB (tools/ci/asset_budgets.txt)"
    fi
    pack=""; [[ "$path" =~ ^(assets/models/[^/]+)/ ]] && pack="${BASH_REMATCH[1]}"
    if [ -n "$pack" ] && [[ "$licenses" != *$'\n'"$pack/LICENSE.txt"$'\n'* ]]; then
        err "$path" "$pack/ has no LICENSE.txt (in-house, or source URL + licence + author for third-party art)"
    fi
done < <(tree_sizes HEAD)

while read -r path; do
    err "$path" "$path: .blend sources go on the deweyserver share (Z:\\art-sources), only exports in the repo"
done < <(git ls-tree -r --name-only HEAD | grep -iE '\.blend[0-9]*$')

total=$(tree_sizes HEAD | awk -F'\t' '{ s += $2 } END { print s + 0 }')
delta=""
if [ -n "$BASE" ]; then
    was=$(tree_sizes "$BASE" | awk -F'\t' '{ s += $2 } END { print s + 0 }')
    d=$((total - was))
    delta=", change against base $([ "$d" -ge 0 ] && echo +)$((d / 1024)) KB"
fi
echo "assets: $models models in LFS ($((lfs_bytes / 1024)) KB), assets/ $((total / 1024)) KB$delta, $bad problems"
[ "$bad" -eq 0 ]
