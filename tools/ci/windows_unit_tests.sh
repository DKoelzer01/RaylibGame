#!/bin/bash
# (#5961) One of the four parts of the hosted unit tests (pr-checks.yml jobs windows-tests and linux-tests), each on
# its own VM:
#   tools/ci/windows_unit_tests.sh 1|2|3|4 EXE XML        (from the repo root: some tests read resources/)
# Parts 1, 2 and 3 name their suites; part 4 is every test they do not name, so a new or renamed suite lands there. The
# tests in tools/ci/known_gtest_failures.txt are left out of all four blocking parts; part 4's job runs them in a
# separate report-only step (continue-on-error, pr-checks.yml "Known failing unit tests"). Before running, the
# four parts' listed test counts must add up to the whole blocking list's (a suite named in both parts would make
# them differ).
# Balanced on the Windows per-suite times from run 52056451856 (seconds: part 1 630, part 2 793, part 3 659, part 4 706).
set -uo pipefail
suites1='SweHybrid.*:SweFilm.*:Swe3Share.*:SweColumns.*:SweScenesAuto.*:IpbfBench.*'
suites2='Structures.*:StructShell.*:S0Sites.*:SweSites.*:FluidStateHash.*'
suites3='S0World.*:S0Cases.*:S0Openings.*:SweReach.*'
usage="usage: $0 1|2|3|4 EXE XML"
part=${1:?$usage}
exe=${2:?$usage}
xml=${3:?$usage}
here=$(dirname "$0")
known=$(bash "$here/gtest_filter.sh" --only) || exit 1
declare -A filters=(
  [1]="$suites1${known:+-$known}"
  [2]="$suites2${known:+-$known}"
  [3]="$suites3${known:+-$known}"
  [4]="*-$suites1:$suites2:$suites3${known:+:$known}"
)
case "$part" in
  1|2|3|4) filter="${filters[$part]}" ;;
  *) echo "$usage" >&2; exit 2 ;;
esac
# test lines of --gtest_list_tests are indented, suite lines are not; grep -c fails on a count of 0
count() { "$exe" --gtest_list_tests --gtest_filter="$1" | grep -c '^  '; }
fail_list() { echo "::error::game_tests --gtest_list_tests failed or a part listed no test"; exit 1; }
all=$(count "$(bash "$here/gtest_filter.sh")") || fail_list
sum=0
listed=
for p in 1 2 3 4; do
  n=$(count "${filters[$p]}") || fail_list
  sum=$((sum + n))
  listed+="${listed:+ + }part $p $n"
done
echo "tests listed: $all = $listed; this job: part $part (--gtest_filter=$filter)"
if [ "$sum" -ne "$all" ]; then echo "::error::the four parts list $sum tests, the whole list $all"; exit 1; fi
exec "$exe" --gtest_brief=1 --gtest_output=xml:"$xml" --gtest_filter="$filter"
