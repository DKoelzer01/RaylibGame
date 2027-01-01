#!/bin/bash
# (#5961) One part of the hosted unit tests (pr-checks.yml jobs windows-tests and linux-tests), each on its own VM:
#   tools/ci/windows_unit_tests.sh PART/TOTAL EXE XML        (from the repo root: some tests read resources/)
# TOTAL is 5 (Windows) or 4 (Linux); a bare PART means PART/4. The last part is every test the others do not name, so a
# new or renamed suite lands there. The tests in tools/ci/known_gtest_failures.txt are left out of every part; part 4's
# job runs them in a separate report-only step (pr-checks.yml "Known failing unit tests"). Before running, the parts'
# listed test counts must add up to the whole blocking list's (a suite named in two parts would make them differ).
# Balanced (#6660, #2516) by the suite and test times of runs 53049325145, 53017516767 and 53006761668. Stack.* is split by
# whole tests. Windows (5): part 4 runs the tests in stack4, part 2 every other Stack test, new ones too. Mean test seconds:
# 1037 1040 1035 1066 943. Linux (4): part 2 runs the tests in stack2, part 3 every other Stack test, new ones too. Mean test
# seconds: 987 1078 993 1023. A slow host takes up to about 1.2 times the mean.
set -uo pipefail
usage="usage: $0 PART/TOTAL EXE XML   (TOTAL 5 or 4; a bare PART means PART/4)"
arg=${1:?$usage}
exe=${2:?$usage}
xml=${3:?$usage}
case "$arg" in */*) part=${arg%%/*}; total=${arg#*/} ;; *) part=$arg; total=4 ;; esac
swe='SweHybrid.*:SweFilm.*:Swe3Share.*:SweColumns.*:SweScenesAuto.*:IpbfBench.*'
stack4=Stack.JoinedLakeOfAMovedBoxIsTheSame:Stack.JoinedReachMeetsTheRiverAbove:Stack.BasinsApartSameBits
stack4+=:Stack.JoinedReachesOfATileSameBits:Stack.BasinsLayer24KmNoDeadNodes:Stack.BasinsLayer24KmMatchesDirect
stack4+=:Stack.BasinsLayerCoastJoinsNoNewBigPockets:Stack.ReachesShareNoGround:Stack.SurfKeepsWetNodes
stack4+=:Stack.FineLayerSameBitsAtEveryVectorLevel:Stack.JoinedStageSameBits:Stack.BasinsLayer24KmTable
stack2=Stack.JoinedLakeOfAMovedBoxIsTheSame:Stack.JoinedReachMeetsTheRiverAbove:Stack.BasinsApartSameBits
stack2+=:Stack.JoinedReachesOfATileSameBits
skips=() # per part: tests of its suites that another part runs
case "$total" in
  5) suites=("$swe:SweSites.*:FluidStateHash.*:S0Openings.*"
             'Stack.*:Structures.*'
             'S0World.*:S0Sites.*:StructShell.*'
             "$stack4:SweReach.*")
     skips[1]=$stack4 ;;
  4) suites=("$swe:S0Cases.*:SweReach.*"
             "S0Sites.*:S0World.*:$stack2"
             'Stack.*:StructShell.*')
     skips[2]=$stack2 ;;
  *) echo "$usage" >&2; exit 2 ;;
esac
case "$part" in [1-9]) ;; *) echo "$usage" >&2; exit 2 ;; esac
if [ "$part" -gt "$total" ]; then echo "$usage" >&2; exit 2; fi
here=$(dirname "$0")
known=$(bash "$here/gtest_filter.sh" --only) || exit 1
filters=()
for i in "${!suites[@]}"; do
  out="${skips[$i]:-}"
  out+="${known:+${out:+:}$known}"
  filters+=("${suites[$i]}${out:+-$out}")
done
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
