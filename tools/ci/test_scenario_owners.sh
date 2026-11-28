#!/bin/bash
# (#2223) Tests for tools/ci/scenario_owners.sh (static check 9): a missing scenario owner is an error only for a
# scenario the branch adds (or renames) against BASE; any other ownerless scenario, and every one without a BASE, is a
# warning. A bad owners line is always an error. Builds throwaway git repos under a temp dir; exit 1 on a failed case.
#
#   bash tools/ci/test_scenario_owners.sh
set -uo pipefail
SCRIPT="$(cd "$(dirname "$0")" && pwd)/scenario_owners.sh"
[ -f "$SCRIPT" ] || { echo "test_scenario_owners: no $SCRIPT"; exit 1; }
tmp="$(mktemp -d)"; trap 'rm -rf "$tmp"' EXIT
fails=0; cases=0

# repo <dir>: a fresh repo with an owners file (harness/ -> Tools, water/ -> Water) and one owned scenario, committed
repo() {
    mkdir -p "$1/tests/scenarios" "$1/tools/ci"
    git -C "$1" init -q; git -C "$1" config user.email t@t; git -C "$1" config user.name t; git -C "$1" config core.autocrlf false
    printf '# owners\n^harness/ | Tools\n^water/ | Water\n' > "$1/tools/ci/scenario_owners.txt"
    printf 'SCENARIO("harness/one") {}\n' > "$1/tests/scenarios/harness_one.cpp"
    git -C "$1" add -A; git -C "$1" commit -q -m base
}
# expect <name> <dir> <want exit> <grep -E pattern that must match | -> [<pattern that must not match>] [-- base]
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

# 1. every scenario owned: exit 0, no annotation, the summary line
d="$tmp/c1"; repo "$d"
expect "all owned, no base" "$d" 0 '^owners: 1 scenarios, 0 problems' '^::(error|warning)'
expect "all owned, against HEAD" "$d" 0 '^owners: 1 scenarios, 0 problems' '^::(error|warning)' HEAD

# 2. the branch adds an ownerless scenario: an error naming it
d="$tmp/c2"; repo "$d"; base=$(git -C "$d" rev-parse HEAD)
printf 'SCENARIO("combat/new-one") {}\n' > "$d/tests/scenarios/combat_new.cpp"; git -C "$d" add -A; git -C "$d" commit -q -m add
expect "added ownerless: error" "$d" 1 '^::error.*combat/new-one' '' "$base"
expect "added ownerless, no base: warning" "$d" 0 '^::warning.*combat/new-one' '^::error'

# 3. an ownerless scenario already in BASE (another PR merged it), the branch adds an owned one: a warning only
d="$tmp/c3"; repo "$d"
printf 'SCENARIO("combat/old-one") {}\n' > "$d/tests/scenarios/combat_old.cpp"; git -C "$d" add -A; git -C "$d" commit -q -m old
base=$(git -C "$d" rev-parse HEAD)
printf 'SCENARIO("water/fresh") {}\n' > "$d/tests/scenarios/water_fresh.cpp"; git -C "$d" add -A; git -C "$d" commit -q -m fresh
expect "ownerless in base: warning, exit 0" "$d" 0 '^::warning.*combat/old-one' '^::error' "$base"

# 4. a rename to an ownerless name counts as added
d="$tmp/c4"; repo "$d"; base=$(git -C "$d" rev-parse HEAD)
printf 'SCENARIO("misc/renamed") {}\n' > "$d/tests/scenarios/harness_one.cpp"; git -C "$d" add -A; git -C "$d" commit -q -m rename
expect "renamed to ownerless: error" "$d" 1 '^::error.*misc/renamed' '' "$base"

# 5. a bad owners line is an error with or without a base
d="$tmp/c5"; repo "$d"; base=$(git -C "$d" rev-parse HEAD)
printf '^harness/ | Nobody\n' > "$d/tools/ci/scenario_owners.txt"; git -C "$d" add -A; git -C "$d" commit -q -m bad
expect "bad owner name: error" "$d" 1 '^::error.*Nobody' '' "$base"
expect "bad owner name, no base: error" "$d" 1 '^::error.*Nobody' ''
printf '^harness/\n' > "$d/tools/ci/scenario_owners.txt"
expect "line without an owner: error" "$d" 1 '^::error.*no " \| <owner>"' ''

# 6. a base that is not a commit: as no base (warnings), and it says so
d="$tmp/c6"; repo "$d"
printf 'SCENARIO("combat/x") {}\n' > "$d/tests/scenarios/combat_x.cpp"
expect "unknown base: warning" "$d" 0 '^::warning.*combat/x' '^::error' 0123456789abcdef0123456789abcdef01234567

echo "test_scenario_owners: $((cases - fails)) of $cases passed"
[ "$fails" -eq 0 ]
