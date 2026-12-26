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
        REF=refs/heads/main RUN="$tmp/$case/run" GITHUB_EVENT_NAME="${event:-}" GITHUB_STEP_SUMMARY="$tmp/$case/summary.md" \
        bash tools/ci/save_summary.sh cpu) > "$out" 2>&1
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

# (#5791) the job summary: what ran when the limit stopped a step, and the share of the headless list
says() {
    if ! grep -q -F -- "$2" "$tmp/$1/summary.md" 2> /dev/null; then
        echo "case $1: the summary does not say '$2'"
        sed 's/^/    /' "$tmp/$1/summary.md" 2> /dev/null
        fail=1
    fi
}

mkdir -p "$tmp/limit/run/scenarios"
printf 'scenarios-1.log started 3\n' > "$tmp/limit/run/rc-part1.txt"
printf 'scenarios-2.log 1 3\n' > "$tmp/limit/run/rc-part2.txt"
printf 'scenarios-gpudraw.log started 4\n' > "$tmp/limit/run/rc-gpudraw.txt"
printf '20 3\n' > "$tmp/limit/run/scenario-share.txt"
result limit part1 a PASS
result limit part1 b RUNNING
result limit part2 c PASS
result limit part2 d FAIL
result limit part2 e SKIP
result limit gpudraw f PASS
printf '{\n  "runs": [\n  "verdict": "PASS"\n  ]\n}\n' > "$tmp/limit/run/scenarios/part2/results.json"
event=schedule run_summary limit && {
    says limit 'headless scenarios: stopped at the limit, 3 of 6 ran** (2 passed'
    says limit 'headless scenarios: 2 of the 20 selected passed (10%), 3 ran (15%).** Skip-listed and filtered scenarios are not counted. This scheduled run takes fifth 3 of 5 (6 scenarios): the other 14 were not part of it.'
    says limit 'gpudraw scenarios: stopped at the limit, 1 of 4 ran** (1 passed'
    says limit 'ran out of time, 3 not run'
    says limit 'ran out of time, 3 not run'
}

mkdir -p "$tmp/timeout/run/scenarios"
printf 'scenarios-1.log started 10\n' > "$tmp/timeout/run/rc-part1.txt"
result timeout part1 a PASS
result timeout part1 b RUNNING
result timeout part1 c RUNNING
result timeout part1 d RUNNING
printf 'scenario: a -> PASS\n' > "$tmp/timeout/run/scenarios-1.log"
run_summary timeout && {
    expect_text timeout '^step: scenarios-1.log' 'ran out of time, 6 not run'
    expect_text timeout '^step: scenarios-1.log' 'ran 4 of 10 planned'
}

mkdir -p "$tmp/whole/run/scenarios"
printf 'scenarios-1.log 0 2\n' > "$tmp/whole/run/rc-part1.txt"
result whole part1 a PASS
result whole part1 b PASS
event=workflow_dispatch run_summary whole && {
    says whole 'headless scenarios: 2 of the 2 selected passed (100%), 2 ran (100%).** Skip-listed and filtered scenarios are not counted.'
    if grep -q 'stopped at the limit' "$tmp/whole/summary.md"; then echo "case whole: says stopped"; fail=1; fi
}

mkdir -p "$tmp/timeout-verdict/run/scenarios"
printf 'scenarios-1.log 1 3\n' > "$tmp/timeout-verdict/run/rc-part1.txt"
result timeout-verdict part1 t TIMEOUT
result timeout-verdict part1 u TIMEOUT
result timeout-verdict part1 v PASS
printf 'scenario: u -> FAIL: timed out in step x\n' > "$tmp/timeout-verdict/run/scenarios-1.log"
run_summary timeout-verdict && {
    expect timeout-verdict '^scenario: t -> FAIL' 1
    expect timeout-verdict '^scenario: u -> FAIL' 1
    expect timeout-verdict '-> FAIL' 2
    expect_text timeout-verdict '^scenario: t -> FAIL' 'timed out (verdict TIMEOUT)'
}

exit $fail
