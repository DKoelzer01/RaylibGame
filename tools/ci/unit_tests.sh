#!/bin/bash
# (#5377) One part of the self-hosted nightly's unit tests: tools/ci/unit_tests.sh rest|swe1|swe2
#   swe1   the Swe* suites named in swe1 below
#   swe2   every other shallow water suite (Swe*), so a new Swe suite lands here
#   rest   every other test, so a new non-Swe suite lands here
# The three filters come from the two patterns below, and their listed test counts must add up to the whole binary's.
# swe1 and swe2 were balanced by the per-suite times in the gtest XML of hosted PR-check runs 51063320718 and
# 51068451153 (189 s and 185 s of about 374 s for Swe*).
# Needs RUN (the log folder) and TESTS or OUT (the build folder) in the environment.
set -uo pipefail
swe='Swe*'
swe1='SweHybrid.*:SweScenesAuto.*:Swe3Deep.*' # suites of $swe only
part=${1:-}
case "$part" in
  rest) filter="-$swe" ;;
  swe1) filter="$swe1" ;;
  swe2) filter="$swe-$swe1" ;;
  *) echo "usage: $0 rest|swe1|swe2" >&2; exit 2 ;;
esac
tests=${TESTS:-${OUT:?}/bin/game_tests}
echo "load (1 min) at start: $(cut -d' ' -f1 /proc/loadavg); cores: $(nproc); CPU quota: ${BUILD_JOBS:-not set}"
# test lines of --gtest_list_tests are indented, suite lines are not
count() { "$tests" --gtest_list_tests --gtest_filter="$1" | grep -c '^  '; }
all=$(count '*') && in_rest=$(count "-$swe") && in_swe1=$(count "$swe1") && in_swe2=$(count "$swe-$swe1") || { echo "::error::game_tests --gtest_list_tests failed or a part listed no test"; exit 1; }
echo "tests listed: $all = rest $in_rest + swe1 $in_swe1 + swe2 $in_swe2; this step: $part (--gtest_filter=$filter)"
if [ $((in_rest + in_swe1 + in_swe2)) -ne "$all" ]; then echo "::error::the three parts do not add up to the $all listed tests"; exit 1; fi
mkdir -p "${RUN:?}"
log="$RUN/game_tests-$part.log"
timeout 840 "$tests" --gtest_filter="$filter" > "$log" 2>&1
rc=$?
grep -E '^\[  (PASSED|FAILED)  \]|tests? ran' "$log" | tail -5
echo "slowest tests:"
grep -E '^\[       OK \] .* \([0-9]+ ms\)$' "$log" | sed -E 's/.*\] (.*) \(([0-9]+) ms\)$/\2 ms  \1/' | sort -rn | head -10
if [ "$rc" -ne 0 ]; then
  [ "$rc" -eq 124 ] && echo "game_tests ($part) hit the 840 s limit; last test started:" && grep -E '^\[ RUN      \]' "$log" | tail -1
  grep -E '^\[  FAILED  \]' "$log" | head -20
  tail -40 "$log"
  exit "$rc"
fi
