#!/bin/bash
# Build the work tree and run the task's test (#2095). Runs inside the llm-bench container in /work. Prints a short,
# model-friendly result (errors or the test's tail) and appends one timing line per call to /run/rounds.tsv:
#   <label> <start> <end> <build_s> <exit>
# Usage: testcmd.sh [label]   (TEST_CMD and KIND come from the environment)
label=${1:-round}
OUT=/cache/out; JOBS=${JOBS:-4}
t0=$(date +%s.%N)
# /work belongs to another uid than the container's: without this git refuses it, the build gets no commit hash, and
# the game's "segv: the build" check fails (#2214, Tools and CI's b2264)
export GIT_CONFIG_COUNT=1 GIT_CONFIG_KEY_0=safe.directory GIT_CONFIG_VALUE_0='*'
# (#2706) builds hold one of deweyserver's machine-wide compile slots (/compile-slots, tools/ci/compile_slot.sh) when mounted
CSLOT=""; [ -f /compile-slots/compile_slot.sh ] && CSLOT="bash /compile-slots/compile_slot.sh --"
# KIND plain (scripts, static checks: no $GAME/$TESTS in the command) needs no game build
# (#4612) cached-build shortcut only for commands that run no game: a unit-kind job whose test command also runs
# $GAME --scenario needs the game built from this checkout, so it takes the full build_linux.sh path (re-runs cmake configure)
skip_fast_build() {
  { [ "$KIND" = unit ] || [ "$KIND" = testwrite ]; } && [ -f "$OUT/build/CMakeCache.txt" ] \
    && ! printf '%s' "$TEST_CMD" | grep -qE 'GAME|--scenario'
}
if [ "$KIND" = plain ]; then : > /run/build-last.log; rc=0
elif skip_fast_build; then
  # unit tests need only game_tests (the game's libraries, not the game program); cmake re-configures by itself
  : > /run/build-last.log; rc=0
else $CSLOT bash tools/build_linux.sh --inside --no-gns --out "$OUT" --jobs "$JOBS" > /run/build-last.log 2>&1; rc=$?; fi
if [ $rc = 0 ] && { [ "$KIND" = unit ] || [ "$KIND" = testwrite ] || [ "$KIND" = mixed ] || [ "$KIND" = warm ]; }; then
  # re-run configure first: game_tests' sources are the .cpp files holding a RAYLIBGAME_UNIT_TESTS block, found at
  # configure time, so a file's first test block otherwise builds but runs 0 tests (#2214)
  cmake "$OUT/build" >> /run/build-last.log 2>&1 &&
    $CSLOT cmake --build "$OUT/build" -j "$JOBS" --target game_tests >> /run/build-last.log 2>&1; rc=$?
fi
t1=$(date +%s.%N)
if [ $rc != 0 ]; then
  echo "BUILD FAILED"
  grep -E "error|Error" /run/build-last.log | grep -v -E "^make|Error [0-9]" | head -25
  printf '%s\t%s\t%s\t%s\t%s\n' "$label" "$t0" "$(date +%s.%N)" "$(awk -v a="$t0" -v b="$t1" 'BEGIN{print b-a}')" build_failed >> /run/rounds.tsv
  exit 2
fi
export GAME="$OUT/bin/game" TESTS="$OUT/bin/game_tests"
if [ "$KIND" = scenario ] || [ "$KIND" = mixed ]; then exec 9>> /gpulock/gpu.lock; flock -s -w 1200 9 || true; rm -rf /run/scenario-out; fi
timeout 600 bash -c "$TEST_CMD" > /run/test-last.log 2>&1
trc=$?
if { [ "$KIND" = scenario ] || [ "$KIND" = mixed ]; } && [ $trc = 0 ]; then
  # (#2137) a FAIL verdict now exits 1, but the test command's exit code is not the verdict's: a test_cmd that
  # runs the game more than once (the last code wins) or pipes it can exit 0 while a run failed - the verdicts decide
  n=0; bad=0
  for f in $(find /run/scenario-out -name results.json 2>/dev/null); do
    n=$((n + 1)); [ "$(jq -r .verdict "$f")" = PASS ] || bad=$((bad + 1))
  done
  if [ $n = 0 ]; then
    # no --scenario-out in the test command: the verdict lines in the log ("scenario: <name> -> PASS|FAIL (...)")
    n=$(grep -cE '^scenario: .* -> (PASS|FAIL)' /run/test-last.log); bad=$(grep -cE '^scenario: .* -> FAIL' /run/test-last.log)
    [ "$n" = 0 ] && { echo "no scenario verdict (no results.json, no 'scenario: ... -> PASS|FAIL' line)"; trc=3; }
  fi
  [ $bad -gt 0 ] && trc=1
fi
grep -E "^scenario: check .* FAIL|verdict" /run/test-last.log | head -10
tail -30 /run/test-last.log
echo "exit $trc"
printf '%s\t%s\t%s\t%s\t%s\n' "$label" "$t0" "$(date +%s.%N)" "$(awk -v a="$t0" -v b="$t1" 'BEGIN{print b-a}')" "$trc" >> /run/rounds.tsv
exit $trc
