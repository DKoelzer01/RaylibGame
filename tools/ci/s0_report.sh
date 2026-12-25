#!/bin/bash
# (#5854) Runs the S0 water list (tools/ci/s0_report.txt) with the switch on and writes the result to the run summary.
# Report-only: the workflow step has continue-on-error, so a non-zero exit here never reds the job.
#   tools/ci/s0_report.sh [LIST]
# Needs GAME, TESTS (the binaries) and RUN (the run folder with the warm erosion bake); run from the repo root.
# S0_WRAP: an optional command put before the game's time limit (the workflow passes the GPU lock), so its wait is not
# counted against that limit. Each gtest line runs separately: S0Sites.* gets S0_SITES_LIMIT (default 900 s), every other
# gtest line gets S0_GTEST_LIMIT (default 60 s), and the scenarios get S0_SCENARIO_LIMIT (default 420 s).
# Every "gtest" line of the list needs at least one passed test.
set -uo pipefail
list=${1:-$(dirname "$0")/s0_report.txt}
export RAYLIBGAME_WATER_S0=1
summary=${GITHUB_STEP_SUMMARY:-/dev/null}
out=${RUN:?}/s0-report
rm -rf "$out"; mkdir -p "$out"
entries() { tr -d '\r' < "$list" | awk -v k="$1" '$1 == k { print $2 }'; }
bad=0
say() { echo "$1" | tee -a "$summary"; }
fail() { bad=$((bad + 1)); say "- **FAIL** $1"; echo "::warning::S0 report (report-only): $1"; }
say "### S0 water, switch on (report-only, #5854)"

scenarios=$(entries scenario)
filter=$(entries gtest | paste -sd: -)
[ -n "$scenarios" ] && [ -n "$filter" ] || { fail "the list $list has no scenario or no gtest line"; exit 1; }

gtest_limit=${S0_GTEST_LIMIT:-60}
sites_limit=${S0_SITES_LIMIT:-900}
scenario_limit=${S0_SCENARIO_LIMIT:-420}

# not --gtest_brief: the OK lines are how each gtest line of the list is checked. Each pattern runs separately
# so the slow S0Sites.* (59 tests) does not eat the other lines' 60 s.
ok=""
idx=0
before=$bad
while IFS= read -r pattern; do
    idx=$((idx + 1))
    limit=$gtest_limit; [ "$pattern" = "S0Sites.*" ] && limit=$sites_limit
    timeout -k 10 "$limit" "${TESTS:?}" --gtest_filter="$pattern" > "$out/gtests-$idx.log" 2>&1
    rc=$?
    if [ "$rc" = 124 ]; then fail "gtest $pattern: time limit (${limit} s) reached"
    elif [ "$rc" != 0 ]; then fail "gtest $pattern: exit $rc"; fi
    ok="$ok $(tr -d '\r' < "$out/gtests-$idx.log" | grep -oE '\[       OK \] [^ ]+' | awk '{ print $NF }')"
done < <(entries gtest)
passed=$(for f in "$out"/gtests-*.log; do sed -n 's/^\[  PASSED  \] \([0-9]*\) tests\{0,1\}\..*/\1/p' "$f" | tail -1; done | awk '{ s += $1 } END { print s + 0 }')
while IFS= read -r pattern; do
    found=0
    for name in $ok; do
        # shellcheck disable=SC2053 # the list's pattern is a glob
        [[ $name == $pattern ]] && { found=1; break; }
    done
    [ "$found" = 1 ] || fail "gtest $pattern: no test passed"
done < <(entries gtest)
if [ "$bad" = "$before" ]; then say "- gtests: ${passed:-0} passed"
else
    grep -hE '^\[  FAILED  \]' "$out"/gtests-*.log | head -20 | tee -a "$summary" || true
    for f in "$out"/gtests-*.log; do tail -10 "$f"; done
fi

# the game reads resources/ and saves/ from the run folder
game=${GAME:?}
# shellcheck disable=SC2086 # S0_WRAP is a command and its arguments
(cd "$RUN" && ${S0_WRAP:-} timeout -k 10 "$scenario_limit" "$game" --scenario "$(echo "$scenarios" | paste -sd, -)" \
    --scenario-no-record --scenario-out "$out/scenarios") > "$out/game.log" 2>&1
rc=$?
for name in $scenarios; do
    line=$(tr -d '\r' < "$out/game.log" | grep -E "^scenario: $name -> " | tail -1)
    case "$line" in
        "scenario: $name -> PASS"*) say "- $name: PASS" ;;
        "") if [ "$rc" = 124 ]; then fail "$name: no verdict, time limit (${scenario_limit} s) reached"
            else fail "$name: no verdict (exit $rc)"; fi ;;
        *) fail "$(echo "$line" | cut -c11-210)" ;;
    esac
done
if [ "$rc" != 0 ]; then
    if [ "$rc" = 124 ]; then fail "the scenario run reached its time limit (${scenario_limit} s)"
    elif [ "$bad" = 0 ]; then fail "the scenario run exited $rc"; fi
    tail -30 "$out/game.log"
fi
say "S0 report: $bad failure(s)"
[ "$bad" = 0 ]
