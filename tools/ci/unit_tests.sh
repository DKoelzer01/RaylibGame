#!/bin/bash
# (#5377) One half of the self-hosted nightly's unit tests: tools/ci/unit_tests.sh rest|water
#   water  the water simulation suites: Swe* (shallow water), Ipbf* (particle water solver), Fluid* (the fluid sim)
#   rest   every other test, so a new suite lands here
# Both filters come from the one pattern below, and their listed test counts must add up to the whole binary's.
# Needs RUN (the log folder) and TESTS or OUT (the build folder) in the environment.
set -uo pipefail
water='Swe*:Ipbf*:Fluid*'
half=${1:-}
case "$half" in
  rest) filter="-$water" ;;
  water) filter="$water" ;;
  *) echo "usage: $0 rest|water" >&2; exit 2 ;;
esac
tests=${TESTS:-${OUT:?}/bin/game_tests}
echo "load (1 min) at start: $(cut -d' ' -f1 /proc/loadavg); cores: $(nproc); CPU quota: ${BUILD_JOBS:-not set}"
# test lines of --gtest_list_tests are indented, suite lines are not
count() { "$tests" --gtest_list_tests --gtest_filter="$1" | grep -c '^  '; }
all=$(count '*') && in_water=$(count "$water") && in_rest=$(count "-$water") || { echo "::error::game_tests --gtest_list_tests failed or listed no test"; exit 1; }
echo "tests listed: $all = rest $in_rest + water $in_water; this step: $half (--gtest_filter=$filter)"
if [ $((in_rest + in_water)) -ne "$all" ]; then echo "::error::the two halves do not add up to the $all listed tests"; exit 1; fi
mkdir -p "${RUN:?}"
log="$RUN/game_tests-$half.log"
timeout 840 "$tests" --gtest_filter="$filter" > "$log" 2>&1
rc=$?
grep -E '^\[  (PASSED|FAILED)  \]|tests? ran' "$log" | tail -5
echo "slowest tests:"
grep -E '^\[       OK \] .* \([0-9]+ ms\)$' "$log" | sed -E 's/.*\] (.*) \(([0-9]+) ms\)$/\2 ms  \1/' | sort -rn | head -10
if [ "$rc" -ne 0 ]; then
  [ "$rc" -eq 124 ] && echo "game_tests ($half) hit the 840 s limit; last test started:" && grep -E '^\[ RUN      \]' "$log" | tail -1
  grep -E '^\[  FAILED  \]' "$log" | head -20
  tail -40 "$log"
  exit "$rc"
fi
