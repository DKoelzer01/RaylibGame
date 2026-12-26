#!/bin/sh
# (#6431) Both ways of the stall detector: harness/stall-detect must end FAIL/STALLED naming
# the frozen step, harness/stall-slow must PASS with every no-progress gap under the threshold.
# $GAME is the built game binary.
set -u

fail() { echo "FAIL: $1"; FAILED=1; }
FAILED=0

tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

# --- stall-detect: expect non-zero exit, FAIL/STALLED naming the step and the waiting string ---
"$GAME" --scenario harness/stall-detect --scenario-no-record --scenario-out "$tmp/stall" > "$tmp/stall.log" 2>&1
rc=$?
if [ "$rc" -eq 0 ]; then fail "harness/stall-detect exited 0, want non-zero (FAIL)"; fi
grep -q -- '-> FAIL' "$tmp/stall.log" || fail "harness/stall-detect log lacks '-> FAIL'"
grep -q 'STALLED' "$tmp/stall.log" || fail "harness/stall-detect log lacks STALLED"
grep -q 'freeze the sim and wait' "$tmp/stall.log" || fail "harness/stall-detect log lacks the step name 'freeze the sim and wait'"
grep -q 'the sim to advance while paused' "$tmp/stall.log" || fail "harness/stall-detect log lacks the waiting string 'the sim to advance while paused'"
stall_results=$(find "$tmp/stall" -name results.json 2>/dev/null | head -n 1)
if [ -z "$stall_results" ]; then
    fail "harness/stall-detect wrote no results.json under $tmp/stall"
else
    grep -q '"verdict": "FAIL"' "$stall_results" || fail "harness/stall-detect results.json lacks verdict FAIL"
    grep -qE '"max_no_progress_seconds": [2-9]' "$stall_results" || fail "harness/stall-detect results.json lacks max_no_progress_seconds >= 2"
fi

# --- stall-slow: expect exit 0, PASS, and a no-progress max under the 2 s threshold ---
"$GAME" --scenario harness/stall-slow --scenario-no-record --scenario-out "$tmp/slow" > "$tmp/slow.log" 2>&1
rc=$?
if [ "$rc" -ne 0 ]; then fail "harness/stall-slow exited $rc, want 0 (PASS)"; fi
slow_results=$(find "$tmp/slow" -name results.json 2>/dev/null | head -n 1)
if [ -z "$slow_results" ]; then
    fail "harness/stall-slow wrote no results.json under $tmp/slow"
else
    grep -q '"verdict": "PASS"' "$slow_results" || fail "harness/stall-slow results.json lacks verdict PASS"
    # Value < 2: extract it and compare numerically with awk (POSIX; grep -o gives the number).
    max_gap=$(grep -o '"max_no_progress_seconds": [0-9.]*' "$slow_results" | head -n 1 | awk '{print $2}')
    if [ -z "$max_gap" ]; then
        fail "harness/stall-slow results.json lacks max_no_progress_seconds"
    elif ! awk -v v="$max_gap" 'BEGIN { exit !(v < 2) }'; then
        fail "harness/stall-slow max_no_progress_seconds $max_gap is not < 2"
    fi
fi

if [ "$FAILED" -ne 0 ]; then
    echo "FAIL: harness_stalled_check"
    exit 1
fi
echo PASS
exit 0
