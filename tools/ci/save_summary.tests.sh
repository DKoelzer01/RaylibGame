#!/bin/bash
set -u
fail=0
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
root=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
fl() { printf '%s/fail_lines.txt' "$tmp/$1/ws/ci-persist/summaries/42/cpu"; }

result() {
    local case=$1 part=$2 scenario=$3 verdict=$4
    local d="$tmp/$case/run/scenarios/$part/$scenario"
    mkdir -p "$d"
    printf '{\n  "scenario": "%s",\n  "verdict": "%s"\n}\n' "$scenario" "$verdict" > "$d/results.json"
}

run_summary() {
    local case=$1
    local out="$tmp/$case/out.txt"
    (cd "$root" && RUNNER_WORKSPACE="$tmp/$case/ws" GITHUB_RUN_ID=42 \
        REF=refs/heads/main RUN="$tmp/$case/run" bash tools/ci/save_summary.sh cpu) > "$out" 2>&1
    if [ ! -f "$(fl "$case")" ]; then
        echo "case $case: fail_lines.txt missing"
        sed 's/^/    /' "$out"
        fail=1
        return 1
    fi
    return 0
}

expect() {
    local case=$1 pattern=$2 count=$3 actual
    actual=$(grep -c -E -- "$pattern" "$(fl "$case")" 2> /dev/null || true)
    if [ "$actual" != "$count" ]; then
        echo "case $case: pattern '$pattern' count $actual, wanted $count"
        fail=1
    fi
}

expect_text() {
    local case=$1 pattern=$2 text=$3
    if ! grep -E -- "$pattern" "$(fl "$case")" 2> /dev/null | grep -q -F -- "$text"; then
        echo "case $case: no line matching '$pattern' contains '$text'"
        fail=1
    fi
}

mkdir -p "$tmp/cascade/run/scenarios"
printf 'scenarios-1.log started 10\n' > "$tmp/cascade/run/rc-part1.txt"
result cascade part1 a RUNNING
result cascade part1 b RUNNING
result cascade part1 c RUNNING
result cascade part1 d PASS
printf 'scenario: d -> PASS\n' > "$tmp/cascade/run/scenarios-1.log"
printf 'scenarios-2.log started 8\n' > "$tmp/cascade/run/rc-part2.txt"
result cascade part2 e RUNNING
result cascade part2 f RUNNING
printf 'scenario: f -> FAIL\n' > "$tmp/cascade/run/scenarios-2.log"
run_summary cascade && {
    expect cascade '^step:' 2
    expect cascade 'still RUNNING' 0
    expect_text cascade '^step: scenarios-1.log' 'ran 4 of 10 planned'
    expect_text cascade '^step: scenarios-1.log' '3 left RUNNING'
    expect_text cascade '^step: scenarios-2.log' 'ran 2 of 8 planned'
    expect_text cascade '^step: scenarios-2.log' '2 left RUNNING'
}

mkdir -p "$tmp/finished-part/run/scenarios"
printf 'scenarios-1.log 1 5\n' > "$tmp/finished-part/run/rc-part1.txt"
result finished-part part1 g RUNNING
result finished-part part1 h PASS
printf 'scenario: h -> PASS\n' > "$tmp/finished-part/run/scenarios-1.log"
run_summary finished-part && {
    expect finished-part 'still RUNNING' 1
    expect finished-part '^step:' 0
    expect_text finished-part 'scenario: g' 'scenario: g -> FAIL: still RUNNING'
}

mkdir -p "$tmp/mixed/run/scenarios"
printf 'scenarios-1.log started 5\n' > "$tmp/mixed/run/rc-part1.txt"
result mixed part1 i RUNNING
result mixed part1 j RUNNING
printf 'scenarios-2.log 1 5\n' > "$tmp/mixed/run/rc-part2.txt"
result mixed part2 k RUNNING
printf 'scenario: k -> FAIL\n' > "$tmp/mixed/run/scenarios-2.log"
run_summary mixed && {
    expect mixed '^step:' 1
    expect mixed '2 left RUNNING' 1
    expect mixed 'still RUNNING' 1
    expect_text mixed 'scenario: k' 'scenario: k -> FAIL: still RUNNING'
}

# (#2433) host_load is the 6th column, after reason; empty when null or missing.
mkdir -p "$tmp/load/run/scenarios"
i=0
for stamp in '"host_load": 3.25, "cores": 8' '"host_load": null, "cores": 8' '"cores": 8'; do
    i=$((i + 1))
    mkdir -p "$tmp/load/run/scenarios/s$i"
    printf '{\n  "scenario": "s%s",\n  "verdict": "PASS",\n  "reason": "r",\n  "stamp": {%s},\n}\n' "$i" "$stamp" \
        > "$tmp/load/run/scenarios/s$i/results.json"
done
run_summary load && {
    got=$(sort "$tmp/load/ws/ci-persist/summaries/42/cpu/scenarios.tsv" | awk -F'\t' '{ printf "%s,%s,%d,%s,%s;", $1, $2, NF, $5, $6 }')
    want='s1,PASS,6,r,3.25;s2,PASS,6,r,;s3,PASS,6,r,;'
    if [ "$got" != "$want" ]; then
        echo "case load: scenarios.tsv '$got', wanted '$want'"
        fail=1
    fi
}

exit $fail
