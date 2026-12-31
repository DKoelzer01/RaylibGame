#!/bin/bash
# (#5961) One part of the hosted unit tests (pr-checks.yml jobs windows-tests and linux-tests), each on its own VM:
#   tools/ci/windows_unit_tests.sh PART/TOTAL EXE XML        (from the repo root: some tests read resources/)
# TOTAL is 5 (Windows) or 4 (Linux); a bare PART means PART/4. The last part is every test the others do not name, so a
# new or renamed suite lands there. The tests in tools/ci/known_gtest_failures.txt are left out of every part; part 4's
# job runs them in a separate report-only step (pr-checks.yml "Known failing unit tests"). Before running, the parts'
# listed test counts must add up to the whole blocking list's (a suite named in two parts would make them differ).
# Balanced (#6660) on the mean per-suite times of runs 52225993247 and 52247099160, terrain's Stack suite included, in
# seconds: five parts on Windows 709 726 681 711 748; four on Linux 742 710 722 702.
set -uo pipefail
usage="usage: $0 PART/TOTAL EXE XML   (TOTAL 5 or 4; a bare PART means PART/4)"
arg=${1:?$usage}
exe=${2:?$usage}
xml=${3:?$usage}
case "$arg" in */*) part=${arg%%/*}; total=${arg#*/} ;; *) part=$arg; total=4 ;; esac
swe='SweHybrid.*:SweFilm.*:Swe3Share.*:SweColumns.*:SweScenesAuto.*:IpbfBench.*'
case "$total" in
  5) suites=("$swe:SweSites.*:FluidStateHash.*"
             'S0Sites.*:Structures.*'
             'S0World.*:StructShell.*'
             'Stack.*:SweReach.*:S0Openings.*') ;;
  4) suites=("$swe:S0Cases.*:SweReach.*"
             'S0Sites.*:S0World.*:S0Openings.*:SweSites.*'
             'Stack.*:StructShell.*') ;;
  *) echo "$usage" >&2; exit 2 ;;
esac
case "$part" in [1-9]) ;; *) echo "$usage" >&2; exit 2 ;; esac
if [ "$part" -gt "$total" ]; then echo "$usage" >&2; exit 2; fi
here=$(dirname "$0")
known=$(bash "$here/gtest_filter.sh" --only) || exit 1
filters=()
for s in "${suites[@]}"; do filters+=("$s${known:+-$known}"); done
named=$(IFS=:; echo "${suites[*]}")
filters+=("*-$named${known:+:$known}")
filter="${filters[$((part - 1))]}"
# test lines of --gtest_list_tests are indented, suite lines are not; grep -c fails on a count of 0
count() { "$exe" --gtest_list_tests --gtest_filter="$1" | grep -c '^  '; }
fail_list() { echo "::error::game_tests --gtest_list_tests failed or a part listed no test"; exit 1; }
all=$(count "$(bash "$here/gtest_filter.sh")") || fail_list
sum=0
listed=
for p in "${!filters[@]}"; do
  n=$(count "${filters[$p]}") || fail_list
  sum=$((sum + n))
  listed+="${listed:+ + }part $((p + 1)) $n"
done
echo "tests listed: $all = $listed; this job: part $part/$total (--gtest_filter=$filter)"
if [ "$sum" -ne "$all" ]; then echo "::error::the $total parts list $sum tests, the whole list $all"; exit 1; fi
exec "$exe" --gtest_brief=1 --gtest_output=xml:"$xml" --gtest_filter="$filter"
