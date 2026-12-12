#!/bin/bash
# (#3589) Runs game_tests built with RAYLIBGAME_SANITIZE (ASan + UBSan) in 6 gtest shards plus the two slow Factory tests
# on their own, all in parallel (about 3.5 min for the shards, the Factory pair 200+ s each under ASan), and prints a summary.
#   tools/ci/sanitizer_run.sh BIN LOGDIR      BIN = the sanitizer game_tests; run from the repository root (the tests read
#                                             resources/ and assets/ from the working directory)
# Excluded: ArtModel.RigLoadTime (a wall-clock limit, 1000 ms, too slow under sanitizers). Leaks are not checked
# (detect_leaks=0; LeakSanitizer needs ptrace). Exit code 1 when any sanitizer report or failed test shows up, else 0; the
# workflow job is report-only (continue-on-error) until the two known UBSan findings are fixed (audit: Z:\claude-media\notes\
# tools-and-ci\2026-12-10-sanitizer-audit.md). The summary goes to stdout (the job appends it to the step summary).
BIN="${1:?usage: sanitizer_run.sh BIN LOGDIR}"; LOGDIR="${2:?usage: sanitizer_run.sh BIN LOGDIR}"
SHARDS=6
SLOW='Factory.PlotsTickedOnFourWorkersMatchOneWorker:Factory.SleepingMachinesAndNetworksChangeNothingButTheTime'
mkdir -p "$LOGDIR"; rm -f "$LOGDIR"/san-*.log
export ASAN_OPTIONS=detect_leaks=0:halt_on_error=0:detect_stack_use_after_return=1 UBSAN_OPTIONS=print_stacktrace=1
pids=()
for ((i = 0; i < SHARDS; i++)); do
    GTEST_TOTAL_SHARDS=$SHARDS GTEST_SHARD_INDEX=$i timeout 850 "$BIN" "--gtest_filter=-ArtModel.RigLoadTime:$SLOW" > "$LOGDIR/san-s$i.log" 2>&1 &
    pids+=($!)
done
timeout 1500 "$BIN" "--gtest_filter=$SLOW" > "$LOGDIR/san-slow.log" 2>&1 &
pids+=($!)
for p in "${pids[@]}"; do wait "$p" || true; done
ok=0; ubsan=0; asan=0; failed=0
for f in "$LOGDIR"/san-*.log; do
    ok=$((ok + $(grep -c '^\[       OK' "$f")))
    ubsan=$((ubsan + $(grep -c 'runtime error' "$f")))
    asan=$((asan + $(grep -c 'ERROR: AddressSanitizer' "$f")))
    failed=$((failed + $(grep -c '^\[  FAILED  \] .*\.' "$f")))
done
echo "sanitizers: $ok tests ok, $ubsan UBSan report lines, $asan ASan errors, $failed FAILED lines (logs: $LOGDIR/san-*.log)"
grep -h 'runtime error' "$LOGDIR"/san-*.log | sed 's/^[^ ]*\/src\///' | sort | uniq -c | sort -rn | head -10
grep -h '^\[  FAILED  \] .*\.' "$LOGDIR"/san-*.log | sort -u | head -10
[ "$ubsan" = 0 ] && [ "$asan" = 0 ] && [ "$failed" = 0 ] && [ "$ok" -gt 0 ]
