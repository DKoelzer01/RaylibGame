#!/bin/bash
# (#5854) Runs the S0 water list (tools/ci/s0_report.txt) with the switch on and writes the result to the run summary.
# Report-only: the workflow step has continue-on-error, so a non-zero exit here never reds the job.
#   tools/ci/s0_report.sh [LIST]
# Needs GAME, TESTS (the binaries) and RUN (the run folder with the warm erosion bake); run from the repo root.
# S0_WRAP: an optional command put before the game's time limit (the workflow passes the GPU lock), so its wait is not
# counted against that limit. S0_GTEST_LIMIT and S0_SCENARIO_LIMIT are the two time limits in seconds.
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

gtest_limit=${S0_GTEST_LIMIT:-300}
scenario_limit=${S0_SCENARIO_LIMIT:-360}

# not --gtest_brief: the OK lines are how each gtest line of the list is checked
timeout -k 10 "$gtest_limit" "${TESTS:?}" --gtest_filter="$filter" > "$out/gtests.log" 2>&1
rc=$?
ok=$(tr -d '\r' < "$out/gtests.log" | grep -oE '\[       OK \] [^ ]+' | awk '{ print $NF }')
passed=$(sed -n 's/^\[  PASSED  \] \([0-9]*\) tests\{0,1\}\..*/\1/p' "$out/gtests.log" | tail -1)
before=$bad
if [ "$rc" = 124 ]; then fail "gtests: time limit (${gtest_limit} s) reached"
else
    [ "$rc" = 0 ] || fail "gtests: exit $rc, ${passed:-0} passed"
    while IFS= read -r pattern; do
        found=0
        while IFS= read -r name; do
            # shellcheck disable=SC2053 # the list's pattern is a glob
            [[ $name == $pattern ]] && { found=1; break; }
        done <<< "$ok"
        [ "$found" = 1 ] || fail "gtest $pattern: no test passed"
    done < <(entries gtest)
fi
if [ "$bad" = "$before" ]; then say "- gtests: ${passed:-0} passed"
else
    grep -E '^\[  FAILED  \]' "$out/gtests.log" | head -20 | tee -a "$summary"
    tail -30 "$out/gtests.log"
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
