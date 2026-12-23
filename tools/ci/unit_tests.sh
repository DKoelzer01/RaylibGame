#!/bin/bash
# (#5377) One part of the self-hosted nightly's unit tests: tools/ci/unit_tests.sh rest1|rest2|swe1|swe2|swe3
#   rest1  the Ipbf* and Fluid* suites
#   rest2  every other non-Swe test, so a new non-Swe suite lands here
#   swe1   the Swe* suites named in swe1 below
#   swe2   the Swe* suites named in swe2 below
#   swe3   every other shallow water suite (Swe*), so a new Swe suite lands here
# The five filters come from the patterns below, and their listed test counts must add up to the whole binary's.
# The parts were balanced by the per-suite times in the gtest XML of hosted PR-check run 51253237958 (seconds: rest1
# 236, rest2 240, swe1 258, swe2 249, swe3 about 230).
# Needs RUN (the log folder) and TESTS or OUT (the build folder) in the environment.
set -uo pipefail
rest1='Ipbf*:Fluid*'
swe='Swe*'
swe1='SweHybrid.*:SweScenesAuto.*:Swe3Deep.*' # suites of $swe only
swe2='SweFilm.*:Swe3Share.*'                  # suites of $swe only, none of $swe1
declare -A filters=(
  [rest1]="$rest1"
  [rest2]="*-$swe:$rest1"
  [swe1]="$swe1"
  [swe2]="$swe2"
  [swe3]="$swe-$swe1:$swe2"
)
parts='rest1 rest2 swe1 swe2 swe3'
part=${1:-}
case "$part" in
  rest1|rest2|swe1|swe2|swe3) filter="${filters[$part]}" ;;
  *) echo "usage: $0 rest1|rest2|swe1|swe2|swe3" >&2; exit 2 ;;
esac
tests=${TESTS:-${OUT:?}/bin/game_tests}
echo "load (1 min) at start: $(cut -d' ' -f1 /proc/loadavg); cores: $(nproc); CPU quota: ${BUILD_JOBS:-not set}"
# test lines of --gtest_list_tests are indented, suite lines are not
count() { "$tests" --gtest_list_tests --gtest_filter="$1" | grep -c '^  '; }
fail_list() { echo "::error::game_tests --gtest_list_tests failed or a part listed no test"; exit 1; }
all=$(count '*') || fail_list
sum=0
listed=
for p in $parts; do
  n=$(count "${filters[$p]}") || fail_list
  sum=$((sum + n))
  listed+="${listed:+ + }$p $n"
done
echo "tests listed: $all = $listed; this step: $part (--gtest_filter=$filter)"
if [ "$sum" -ne "$all" ]; then echo "::error::the five parts do not add up to the $all listed tests"; exit 1; fi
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
