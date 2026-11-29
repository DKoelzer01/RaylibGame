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
tree_sizes() {
    git ls-tree -r -l "$1" -- assets 2>/dev/null | while IFS=$'\t' read -r meta path; do
        set -- $meta # mode type sha size
        local sha="$3" size="$4"
        if [ "$size" -lt 200 ] 2>/dev/null; then
            local lfs
            lfs=$(git cat-file -p "$sha" | tr -d '\r' | awk 'NR==1 && $0 != "version https://git-lfs.github.com/spec/v1" { exit } /^size [0-9]+$/ { print $2 }')
            [ -n "$lfs" ] && size="$lfs"
        fi
        printf '%s\t%s\n' "$path" "$size"
    done
}

bad=0
err() { printf '::error file=%s,line=1::%s (#2453, docs/art/assets.md)\n' "$1" "$2"; bad=$((bad + 1)); }

declare -A budget
while read -r ext bytes _; do
    case "$ext" in ''|\#*) continue ;; esac
    budget[$ext]="$bytes"
done < <(tr -d '\r' < "$BUDGETS")

models=0; lfs_bytes=0
while IFS=$'\t' read -r path size; do
    ext="${path##*.}"; ext="${ext,,}"
    [ -n "${budget[$ext]:-}" ] || continue
    models=$((models + 1))
    sha=$(git rev-parse "HEAD:$path")
    head=$(git cat-file -p "$sha" | head -c 200 | head -n 1 | tr -d '\r')
    if [ "$head" != "version https://git-lfs.github.com/spec/v1" ]; then
        err "$path" "$path is committed as a raw binary, not an LFS pointer: install git-lfs (git lfs install), then git rm --cached and add it again"
    fi
    lfs_bytes=$((lfs_bytes + size))
    if [ "$size" -gt "${budget[$ext]}" ]; then
        err "$path" "$path is $((size / 1024)) KB, over the .$ext budget of $((budget[$ext] / 1024)) KB (tools/ci/asset_budgets.txt)"
    fi
    pack=$(printf '%s' "$path" | sed -n 's#^\(assets/models/[^/]*\)/.*#\1#p')
    if [ -n "$pack" ] && [ -z "$(git ls-tree HEAD -- "$pack/LICENSE.txt")" ]; then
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
