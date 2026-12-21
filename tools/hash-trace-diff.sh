#!/bin/bash
# (Step 0 gate) The water/hash-trace scenario prints one HASHTRACE line per step. This script runs the scenario
# in the sandbox with different job-thread counts and diffs the traces: the hashes must be identical.
#
#   tools/hash-trace-diff.sh           # runs with thread counts 1 and 4
#   tools/hash-trace-diff.sh 1 2 8    # runs with thread counts 1, 2 and 8
#   tools/hash-trace-diff.sh --self-test
#
# Run from the repo root (sandbox.sh needs a git checkout on a branch).

set -u

# diff_traces FILE_A FILE_B
# Prints the first differing line pair (file names, line numbers, line contents).
# Returns 0 if identical, 1 if different, 2 if one is empty.
diff_traces() {
    local file_a="$1"
    local file_b="$2"
    
    if [ ! -s "$file_a" ]; then
        echo "empty trace file: $file_a"
        return 2
    fi
    if [ ! -s "$file_b" ]; then
        echo "empty trace file: $file_b"
        return 2
    fi
    
    # use diff to find if they're identical
    local diff_out
    diff_out=$(diff "$file_a" "$file_b" 2>&1)
    if [ $? -eq 0 ]; then
        return 0
    fi
    
    # find first difference from diff output
    # diff output format: "NcM" or "NaM" or "NdM" where N is line number in file_a
    local first_diff
    first_diff=$(echo "$diff_out" | head -1 | grep -o '^[0-9]\+' | head -1)
    if [ -z "$first_diff" ]; then
        first_diff=1
    fi
    
    local line_a
    line_a=$(sed -n "${first_diff}p" "$file_a")
    local line_b
    line_b=$(sed -n "${first_diff}p" "$file_b")
    
    echo "difference at line $first_diff:"
    echo "  $file_a:$first_diff: $line_a"
    echo "  $file_b:$first_diff: $line_b"
    return 1
}

# --self-test mode: no sandbox, no ssh
if [ "${1:-}" = "--self-test" ]; then
    tmp=$(mktemp -d)
    trap 'rm -rf "$tmp"' EXIT
    
    # test 1: identical traces give exit 0
    printf "line1\nline2\nline3\n" > "$tmp/a.txt"
    printf "line1\nline2\nline3\n" > "$tmp/b.txt"
    diff_traces "$tmp/a.txt" "$tmp/b.txt" > /dev/null
    if [ $? -ne 0 ]; then
        echo "self-test 1 failed: identical traces should give exit 0"
        exit 1
    fi
    
    # test 2: traces differing at line 2 give exit 1 and output names the differing step label
    printf "stepA start\nstepB start\nstepC end\n" > "$tmp/a.txt"
    printf "stepA start\nstepB FAIL\nstepC end\n" > "$tmp/b.txt"
    out=$(diff_traces "$tmp/a.txt" "$tmp/b.txt" 2>&1)
    rc=$?
    if [ $rc -ne 1 ]; then
        echo "self-test 2 failed: differing traces should give exit 1, got $rc"
        exit 1
    fi
    # output should mention the step label (e.g. "stepB")
    if ! echo "$out" | grep -q "stepB"; then
        echo "self-test 2 failed: output should name the differing step label"
        exit 1
    fi
    
    # test 3: empty trace file is a failure (exit 2)
    : > "$tmp/a.txt"
    printf "line1\n" > "$tmp/b.txt"
    diff_traces "$tmp/a.txt" "$tmp/b.txt" > /dev/null
    if [ $? -ne 2 ]; then
        echo "self-test 3 failed: empty trace should give exit 2"
        exit 1
    fi
    
    echo "self-test ok"
    exit 0
fi

# normal mode: thread counts from args, default "1 4"
counts="${@:-1 4}"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

first_file=""
first_count=""
count=0

for n in $counts; do
    count=$((count + 1))
    trace_file="$tmp/trace-${n}.txt"
    cmd="RAYLIBGAME_JOB_THREADS=$n \"\$GAME\" --seed 42 --scenario water/hash-trace --scenario-no-record"
    
    echo "running with $n job thread(s)..."
    # run in sandbox, tee the log, extract HASHTRACE lines
    if ! bash tools/sandbox.sh "$cmd" 2>&1 | tee "$tmp/log-$n.txt" | grep -F "HASHTRACE" > "$trace_file"; then
        # sandbox failed or no HASHTRACE lines
        rc=$?
        if [ $rc -ne 0 ]; then
            echo "hash-trace-diff: FAIL (sandbox run failed with exit $rc)"
            exit 2
        fi
        echo "hash-trace-diff: FAIL (no HASHTRACE lines found)"
        exit 2
    fi
    
    # check line count: at least 19
    line_count=$(wc -l < "$trace_file")
    if [ "$line_count" -lt 19 ]; then
        echo "hash-trace-diff: FAIL (trace $n has $line_count lines, expected >= 19)"
        exit 2
    fi
    
    if [ -z "$first_file" ]; then
        first_file="$trace_file"
        first_count="$n"
    else
        # compare against first
        diff_traces "$first_file" "$trace_file"
        rc=$?
        if [ $rc -ne 0 ]; then
            echo "hash-trace-diff: FAIL"
            exit 1
        fi
    fi
done

# all identical
echo "hash-trace-diff: PASS ($count traces, all identical)"
exit 0
