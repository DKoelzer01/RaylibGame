#!/bin/bash
# Self-tests for sanitizer_split.sh (#3589). Prints ok/FAIL per check.
set -uo pipefail
cd "$(dirname "$0")/../.."
split() { bash tools/ci/sanitizer_split.sh "$@"; }
fails=0
check() { # name, rc 0=pass
    if [ "$2" -eq 0 ]; then echo "ok $1"; else echo "FAIL $1"; fails=$((fails + 1)); fi
}
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
{
    printf '%s\n' S0Cases.Issue6298NotchOneMetre S0Sites.ADamBreakAtARiverExitKeepsItsWater S0Cases.Issue6298NotchTwoMetres
    for i in $(seq -w 1 40); do printf 'Suite.T%s\n' "$i"; done
} > "$tmp/list.txt"
cp tools/ci/sanitizer_costs.txt "$tmp/costs.txt"

# Union of all 16 half/part outputs (2x8) equals fixture once each.
: > "$tmp/all.txt"
for h in 0 1; do
    for p in $(seq 0 7); do
        out=$(split --list "$tmp/list.txt" --costs "$tmp/costs.txt" --parts 8 --half "$h" --part "$p") || { echo "FAIL union of 16 parts equals fixture once each"; fails=$((fails+1)); break 2; }
        # Skip empty line; split colon-joined names one per line.
        [ -n "$out" ] && printf '%s\n' "$out" | tr ':' '\n' >> "$tmp/all.txt"
    done
done
if [ "$fails" -eq 0 ] && diff <(sort "$tmp/list.txt") <(sort "$tmp/all.txt") >/dev/null && [ "$(sort "$tmp/all.txt" | uniq -d | wc -l)" -eq 0 ]; then
    check "union of 16 parts equals fixture once each" 0
else
    check "union of 16 parts equals fixture once each" 1
fi

# 3 longs in different parts.
locs=""
for h in 0 1; do for p in $(seq 0 7); do
    out=$(split --list "$tmp/list.txt" --costs "$tmp/costs.txt" --parts 8 --half "$h" --part "$p")
    for n in S0Cases.Issue6298NotchOneMetre S0Sites.ADamBreakAtARiverExitKeepsItsWater S0Cases.Issue6298NotchTwoMetres; do
        case ":$out:" in *":$n:"*) locs="$locs $h:$p";; esac
    done
done; done
[ "$(printf '%s\n' $locs | sort -u | wc -l)" -eq 3 ] && [ "${#locs}" -gt 0 ]; check "3 longs in different parts" $?

split --list "$tmp/list.txt" --costs "$tmp/costs.txt" --parts 8 --plan >/dev/null; check "--plan --parts 8 exits 0" $?

a=$(split --half-for-date 2027-12-31); b=$(split --half-for-date 2028-01-01); a2=$(split --half-for-date 2027-12-31)
[ "$a" != "$b" ] && [ "$a" = "$a2" ]; check "half-for-date 2027-12-31 != 2028-01-01, same date equal" $?

split --half-for-date 2027-02-30 >/dev/null 2>&1; [ $? -ne 0 ]; check "invalid date exits non-zero" $?
split --half-for-date not-a-date >/dev/null 2>&1; [ $? -ne 0 ]; check "malformed date exits non-zero" $?

found=0
for h in 0 1; do for p in $(seq 0 7); do
    split --list "$tmp/list.txt" --costs "$tmp/costs.txt" --parts 8 --half "$h" --part "$p" | tr ':' '\n' | grep -qx 'Suite.T01' && found=1
done; done
[ "$found" -eq 1 ]; check "unlisted filler appears" $?

split --list "$tmp/list.txt" --costs "$tmp/costs.txt" --parts 8 --half 0 --part 8 >/dev/null 2>&1; [ $? -ne 0 ]; check "invalid --part exits non-zero" $?
split --list "$tmp/list.txt" --costs "$tmp/costs.txt" --parts 8 --half 2 --part 0 >/dev/null 2>&1; [ $? -ne 0 ]; check "invalid --half exits non-zero" $?
split --list "$tmp/list.txt" --costs "$tmp/costs.txt" --parts 0 --plan >/dev/null 2>&1; [ $? -ne 0 ]; check "parts<1 exits non-zero" $?

# Costs names exist as TEST definitions.
missing=0
while IFS='|' read -r name _sec; do
    case "$name" in ''|\#*) continue ;; esac
    name=$(printf '%s' "$name" | sed 's/^[[:space:]]*//;s/[[:space:]]*$//')
    [ -n "$name" ] || continue
    suite=${name%%.*}; testname=${name#*.}
    grep -rqE "TEST\($suite, $testname\)" src tests || { echo "missing TEST definition: $name"; missing=1; }
done < tools/ci/sanitizer_costs.txt
check "costs names exist as TEST definitions" $missing

exit $((fails > 0 ? 1 : 0))
