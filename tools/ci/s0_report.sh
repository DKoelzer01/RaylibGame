#!/bin/bash
# (#5854) Runs the S0 water list (tools/ci/s0_report.txt) with the switch on and writes the result to the run summary.
# Report-only: the workflow step has continue-on-error, so a non-zero exit here never reds the job.
#   tools/ci/s0_report.sh [LIST]
# Needs GAME, TESTS (the binaries) and RUN (the run folder with the warm erosion bake); run from the repo root.
# S0_WRAP: an optional command put before the game (the workflow passes the GPU lock).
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

timeout -k 10 300 "${TESTS:?}" --gtest_brief=1 --gtest_filter="$filter" > "$out/gtests.log" 2>&1
rc=$?
passed=$(sed -n 's/^\[  PASSED  \] \([0-9]*\) tests\{0,1\}\..*/\1/p' "$out/gtests.log" | tail -1)
if [ "$rc" = 0 ] && [ "${passed:-0}" -gt 0 ]; then say "- gtests: $passed passed"
else
    fail "gtests: exit $rc, ${passed:-0} passed"
    grep -E '^\[  FAILED  \]' "$out/gtests.log" | head -20 | tee -a "$summary"
    tail -30 "$out/gtests.log"
fi

# the game reads resources/ and saves/ from the run folder
game=${GAME:?}
# shellcheck disable=SC2086 # S0_WRAP is a command and its arguments
(cd "$RUN" && timeout -k 10 540 ${S0_WRAP:-} "$game" --scenario "$(echo "$scenarios" | paste -sd, -)" \
    --scenario-no-record --scenario-out "$out/scenarios") > "$out/game.log" 2>&1
rc=$?
for name in $scenarios; do
    line=$(tr -d '\r' < "$out/game.log" | grep -E "^scenario: $name -> " | tail -1)
    case "$line" in
        "scenario: $name -> PASS"*) say "- $name: PASS" ;;
        "") fail "$name: no verdict (exit $rc)" ;;
        *) fail "$(echo "$line" | cut -c11-210)" ;;
    esac
done
[ "$rc" = 0 ] || { [ "$bad" -gt 0 ] || fail "the scenario run exited $rc"; tail -30 "$out/game.log"; }
say "S0 report: $bad failure(s)"
[ "$bad" = 0 ]
