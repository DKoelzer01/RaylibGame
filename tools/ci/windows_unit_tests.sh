#!/bin/bash
# (#5961) One of the three parts of the hosted Windows unit tests (pr-checks.yml, windows-tests), each on its own VM:
#   tools/ci/windows_unit_tests.sh 1|2|3 EXE XML        (from the repo root: some tests read resources/)
# Parts 1 and 2 name their suites; part 3 is every test they do not name, so a new or renamed suite lands there. The
# tests in tools/ci/known_gtest_failures.txt are left out, as in the Linux job (#5092). Before running, the three parts'
# listed test counts must add up to the whole blocking list's (a suite named in both parts would make them differ).
# Balanced by the per-suite times in the Windows XML of d4aa5f4ef (seconds: part 1 697, part 2 699, part 3 703).
set -uo pipefail
suites1='SweHybrid.*:SweFilm.*:Swe3Share.*:SweColumns.*:SweScenesAuto.*:IpbfBench.*'
suites2='SweReach.*:Structures.*:StructShell.*:S0Sites.*:SweSites.*:FluidStateHash.*'
usage="usage: $0 1|2|3 EXE XML"
part=${1:?$usage}
exe=${2:?$usage}
xml=${3:?$usage}
here=$(dirname "$0")
known=$(bash "$here/gtest_filter.sh" --only) || exit 1
declare -A filters=(
  [1]="$suites1${known:+-$known}"
  [2]="$suites2${known:+-$known}"
  [3]="*-$suites1:$suites2${known:+:$known}"
)
case "$part" in
  1|2|3) filter="${filters[$part]}" ;;
  *) echo "$usage" >&2; exit 2 ;;
esac
# test lines of --gtest_list_tests are indented, suite lines are not; grep -c fails on a count of 0
count() { "$exe" --gtest_list_tests --gtest_filter="$1" | grep -c '^  '; }
fail_list() { echo "::error::game_tests --gtest_list_tests failed or a part listed no test"; exit 1; }
all=$(count "$(bash "$here/gtest_filter.sh")") || fail_list
sum=0
listed=
for p in 1 2 3; do
  n=$(count "${filters[$p]}") || fail_list
  sum=$((sum + n))
  listed+="${listed:+ + }part $p $n"
done
echo "tests listed: $all = $listed; this job: part $part (--gtest_filter=$filter)"
if [ "$sum" -ne "$all" ]; then echo "::error::the three parts list $sum tests, the whole list $all"; exit 1; fi
exec "$exe" --gtest_brief=1 --gtest_output=xml:"$xml" --gtest_filter="$filter"
