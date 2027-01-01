#!/bin/bash
# Tests for tools/ci/gpu_compare.sh
set -u
fail=0
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

# Helper: write a results.json fixture
result() { # <run> <folder> <scenario> <verdict>
    mkdir -p "$tmp/$1/$2/$3"
    printf '{\n  "schema": 1,\n  "scenario": "%s",\n  "verdict": "%s",\n  "reason": ""\n}\n' "$3" "$4" \
        > "$tmp/$1/$2/$3/results.json"
}

# Fixtures
result intel part1 a/same PASS
result amd part1 a/same PASS

result intel part1 b/differs PASS
result amd part1 b/differs FAIL

result intel part1 c/both-fail FAIL
result amd part1 c/both-fail TIMEOUT

result intel part1 d/skip SKIP
result amd part1 d/skip SKIP

result intel part1 e/intel-only PASS

result amd part1 f/amd-only RUNNING

result intel part1 g/twice PASS
result intel part2 g/twice FAIL
result amd part1 g/twice SKIP
result amd part2 g/twice PASS

result intel part1 h/died PASS

# Combined file for amd: repeats a/same as FAIL and adds h/died as ERROR
mkdir -p "$tmp/amd/part1"
printf '{\n  "schema": 1,\n  "runs": [\n{\n  "scenario": "a/same",\n  "verdict": "FAIL"\n},\n{"schema": 1, "scenario": "h/died", "verdict": "ERROR", "reason": "no results.json"}\n  ]\n}\n' \
    > "$tmp/amd/part1/results.json"

# Compare output of gpu_compare.sh
expected='| scenario | Intel | AMD | cause |
|---|---|---|---|
| b/differs | pass | FAIL | |
| c/both-fail | FAIL | FAIL | |
| e/intel-only | pass | missing | |
| f/amd-only | missing | FAIL | |
| g/twice | FAIL | pass | |
| h/died | pass | FAIL | |
| a/same | pass | pass | |
| d/skip | SKIP | SKIP | |'

actual=$(bash "$here/gpu_compare.sh" "$tmp/intel" "$tmp/amd" 2>/dev/null)
rc=$?

if [ $rc -ne 0 ]; then
    echo "gpu_compare.sh exited with $rc, expected 0" >&2
    fail=1
fi

if [ "$actual" != "$expected" ]; then
    echo "Output mismatch:" >&2
    diff <(echo "$expected") <(echo "$actual") >&2
    fail=1
fi

# Error cases: each must exit 2 with empty stdout

# Only one argument
out=$(bash "$here/gpu_compare.sh" "$tmp/intel" 2>/dev/null)
rc=$?
if [ $rc -ne 2 ] || [ -n "$out" ]; then
    echo "Expected exit 2 and empty stdout for single-argument case, got rc=$rc" >&2
    fail=1
fi

# Second dir does not exist
out=$(bash "$here/gpu_compare.sh" "$tmp/intel" "$tmp/nonexistent" 2>/dev/null)
rc=$?
if [ $rc -ne 2 ] || [ -n "$out" ]; then
    echo "Expected exit 2 and empty stdout for nonexistent dir, got rc=$rc" >&2
    fail=1
fi

# First dir exists but is empty
mkdir -p "$tmp/empty"
out=$(bash "$here/gpu_compare.sh" "$tmp/empty" "$tmp/amd" 2>/dev/null)
rc=$?
if [ $rc -ne 2 ] || [ -n "$out" ]; then
    echo "Expected exit 2 and empty stdout for empty dir, got rc=$rc" >&2
    fail=1
fi

if [ $fail -eq 0 ]; then
    echo "gpu_compare tests: ok"
fi

exit $fail
