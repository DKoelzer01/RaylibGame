#!/bin/bash
# (#2453) Tests for tools/ci/asset_budgets.sh (static check 12). Builds throwaway git repos under a temp dir with
# hand-written LFS pointers (no git-lfs needed); exit 1 on a failed case.
#
#   bash tools/ci/test_asset_budgets.sh
set -uo pipefail
SCRIPT="$(cd "$(dirname "$0")" && pwd)/asset_budgets.sh"
[ -f "$SCRIPT" ] || { echo "test_asset_budgets: no $SCRIPT"; exit 1; }
tmp="$(mktemp -d)"; trap 'rm -rf "$tmp"' EXIT
fails=0; cases=0

# repo <dir>: a fresh repo with the budget file (glb 1000 bytes) and one legacy texture, committed
repo() {
    mkdir -p "$1/tools/ci" "$1/assets/textures"
    git -C "$1" init -q; git -C "$1" config user.email t@t; git -C "$1" config user.name t; git -C "$1" config core.autocrlf false
    printf '# budgets\nglb 1000\n' > "$1/tools/ci/asset_budgets.txt"
    head -c 3000 /dev/zero > "$1/assets/textures/old.png"
    git -C "$1" add -A; git -C "$1" commit -q -m base
}
# pointer <file> <size>: an LFS pointer recording <size> bytes
pointer() {
    mkdir -p "$(dirname "$1")"
    printf 'version https://git-lfs.github.com/spec/v1\noid sha256:%064d\nsize %s\n' 0 "$2" > "$1"
}
commit() { git -C "$1" add -A; git -C "$1" commit -q -m "$2"; }
# expect <name> <dir> <want exit> <pattern that must match> <pattern that must not match> [base]
expect() {
    local name="$1" dir="$2" want="$3" must="$4" mustnot="$5"; shift 5
    cases=$((cases + 1))
    local out rc
    out="$(cd "$dir" && bash "$SCRIPT" "$@" 2>&1)"; rc=$?
    local ok=1
    [ "$rc" = "$want" ] || ok=0
    [ -z "$must" ] || grep -qE -- "$must" <<< "$out" || ok=0
    [ -z "$mustnot" ] || ! grep -qE -- "$mustnot" <<< "$out" || ok=0
    if [ "$ok" = 1 ]; then echo "ok   $name"
    else echo "FAIL $name (exit $rc, want $want)"; sed 's/^/     | /' <<< "$out"; fails=$((fails + 1)); fi
}

# 1. no models: ok, the legacy texture counts in the total
d="$tmp/c1"; repo "$d"
expect "no models" "$d" 0 '^assets: 0 models in LFS \(0 KB\), assets/ 2 KB, 0 problems' '^::error'

# 2. a pointer within budget with a LICENSE.txt: ok; the total and the change against base use the pointer's size
d="$tmp/c2"; repo "$d"
pointer "$d/assets/models/rocks/boulder.glb" 900; printf 'in-house\n' > "$d/assets/models/rocks/LICENSE.txt"
commit "$d" model
expect "pointer in budget" "$d" 0 '^assets: 1 models in LFS \(0 KB\), assets/ 3 KB, change against base \+0 KB, 0 problems' '^::error' HEAD~1

# 3. over budget: an error naming the file
d="$tmp/c3"; repo "$d"
pointer "$d/assets/models/rocks/boulder.glb" 5000; printf 'in-house\n' > "$d/assets/models/rocks/LICENSE.txt"
commit "$d" model
expect "over budget" "$d" 1 '::error file=assets/models/rocks/boulder.glb.*over the .glb budget' ''

# 4. a raw binary .glb (git-lfs missing): an error
d="$tmp/c4"; repo "$d"
mkdir -p "$d/assets/models/rocks"; printf 'glTF\x02\x00\x00\x00' > "$d/assets/models/rocks/boulder.glb"
printf 'in-house\n' > "$d/assets/models/rocks/LICENSE.txt"; commit "$d" model
expect "raw binary" "$d" 1 'raw binary, not an LFS pointer' ''

# 5. no LICENSE.txt in the pack: an error
d="$tmp/c5"; repo "$d"
pointer "$d/assets/models/rocks/boulder.glb" 100; commit "$d" model
expect "no licence" "$d" 1 'assets/models/rocks/ has no LICENSE.txt' ''

# 6. a .blend anywhere: an error
d="$tmp/c6"; repo "$d"
mkdir -p "$d/art"; printf 'BLENDER' > "$d/art/ship.blend"; commit "$d" blend
expect "blend source" "$d" 1 '::error file=art/ship.blend.*deweyserver share' ''

# 7. a CRLF budget file still parses (Windows checkouts)
d="$tmp/c7"; repo "$d"
printf '# budgets\r\nglb 1000\r\n' > "$d/tools/ci/asset_budgets.txt"
pointer "$d/assets/models/rocks/boulder.glb" 5000; printf 'in-house\n' > "$d/assets/models/rocks/LICENSE.txt"
commit "$d" crlf
expect "crlf budgets" "$d" 1 'over the .glb budget of 0 KB' ''

echo "test_asset_budgets: $((cases - fails))/$cases passed"
[ "$fails" -eq 0 ]
