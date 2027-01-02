#!/bin/bash
# (#5377) One part of the self-hosted nightly's unit tests: tools/ci/unit_tests.sh <part>
#   18 steps, in order:
#     rest1 rest2 rest3-0 rest3-1 s0a-0 s0a-1 s0a-2 s0b s0b-roof s0b-world s0b-cases
#     swe1-hot swe1 swe2 swe3 swe4 swe4-cap swe4-share
#   15 distinct filters (rest3 and s0a are each sharded, so 18 steps over 15 filters):
#     rest1, rest2, rest3, s0a, s0b, s0b-roof, s0b-world, s0b-cases, swe1-hot, swe1,
#     swe2, swe3, swe4, swe4-cap, swe4-share
#   rest1  the Ipbf* suites
#   rest2  the Fluid* suites and StructShell
#   rest3  every other non-Swe, non-S0 test, so a new non-Swe, non-S0 suite lands here
#   s0a    the S0Sites* suites, sharded over 3 (s0a-0, s0a-1, s0a-2)
#   s0b    every other S0* suite except S0World and S0Cases, so a new S0 suite lands here
#   s0b-roof  the one slow S0World roof test, split out of s0b
#   s0b-world  the other S0World tests
#   s0b-cases  the S0Cases* suites
#   swe1-hot  the slow SweHybrid tests split out of swe1
#   swe1   the other SweHybrid* and SweScenes* suites
#   swe2, swe3  the Swe* suites named below
#   swe4   every other shallow water suite (Swe*), so a new Swe suite lands here
#   swe4-cap  the SweCapFallback* and SweColumns* suites, split out of swe4
#   swe4-share  the Swe3Share* and SweSites* suites, split out of swe4
#   rest3 is sharded over 2 (rest3-0, rest3-1). Gtest filter form: positive patterns,
#   then `-`, then colon-joined negative patterns.
# The 15 distinct filters' listed test counts must add up to the whole binary's.
# Devbox sums before this rebalance (seconds): s0b 1821, swe4 1214, swe1 651; the new
# parts are projected (not measured) at about 286-500 s each, so no part is over about 600 s. The 840 s timeout stays.
# Needs RUN (the log folder) and TESTS or OUT (the build folder) in the environment.
set -uo pipefail
rest1='Ipbf*'
rest2='Fluid*:StructShell.*' # no suite of $rest1 or $swe
s0='S0*'
s0a='S0Sites.*'
swe='Swe*'
# suites of $swe only, each in one of the two
swe2='SweFilm.*:Swe3Deep.*'
swe3='SweReach.*:SweScenesAuto.*'
declare -A filters=(
  [rest1]="$rest1"
  [rest2]="$rest2"
  [rest3]="*-$swe:$rest1:$rest2:$s0"
  [s0a]="$s0a"
  [s0b]='S0*-S0Sites.*:S0World.*:S0Cases.*'
  [s0b-roof]='S0World.ARoofedDigUnderWaterLeavesItAbove'
  [s0b-world]='S0World.*-S0World.ARoofedDigUnderWaterLeavesItAbove'
  [s0b-cases]='S0Cases.*'
  [swe1-hot]='SweHybrid.Seam*:SweHybrid.DigBox*:SweHybrid.BoxRowChangeReprobed:SweHybrid.EvalCacheMatchesFullEvaluate'
  [swe1]='SweHybrid.*:SweScenes.*-SweHybrid.Seam*:SweHybrid.DigBox*:SweHybrid.BoxRowChangeReprobed:SweHybrid.EvalCacheMatchesFullEvaluate'
  [swe2]="$swe2"
  [swe3]="$swe3"
  [swe4]='Swe*-SweHybrid.*:SweScenes.*:SweFilm.*:Swe3Deep.*:SweReach.*:SweScenesAuto.*:SweCapFallback.*:SweColumns.*:Swe3Share.*:SweSites.*'
  [swe4-cap]='SweCapFallback.*:SweColumns.*'
  [swe4-share]='Swe3Share.*:SweSites.*'
)
distinct_filters='rest1 rest2 rest3 s0a s0b s0b-roof s0b-world s0b-cases swe1-hot swe1 swe2 swe3 swe4 swe4-cap swe4-share'
declare -A part_filter part_total part_index
part_filter=(
  [rest1]=rest1 [rest2]=rest2 [rest3-0]=rest3 [rest3-1]=rest3
  [s0a-0]=s0a [s0a-1]=s0a [s0a-2]=s0a
  [s0b]=s0b [s0b-roof]=s0b-roof [s0b-world]=s0b-world [s0b-cases]=s0b-cases
  [swe1-hot]=swe1-hot [swe1]=swe1 [swe2]=swe2 [swe3]=swe3
  [swe4]=swe4 [swe4-cap]=swe4-cap [swe4-share]=swe4-share
)
part_total=([rest3-0]=2 [rest3-1]=2 [s0a-0]=3 [s0a-1]=3 [s0a-2]=3)
part_index=([rest3-0]=0 [rest3-1]=1 [s0a-0]=0 [s0a-1]=1 [s0a-2]=2)
parts='rest1 rest2 rest3-0 rest3-1 s0a-0 s0a-1 s0a-2 s0b s0b-roof s0b-world s0b-cases swe1-hot swe1 swe2 swe3 swe4 swe4-cap swe4-share'
part=${1:-}
if [[ -z ${part_filter[$part]+x} ]]; then echo "usage: $0 ${parts// /|}" >&2; exit 2; fi
filter="${filters[${part_filter[$part]}]}"
tests=${TESTS:-${OUT:?}/bin/game_tests}
echo "load (1 min) at start: $(cut -d' ' -f1 /proc/loadavg); cores: $(nproc); CPU quota: ${BUILD_JOBS:-not set}"
# Count check uses no shard env, so unsharded listings give each distinct filter's full count.
unset GTEST_TOTAL_SHARDS GTEST_SHARD_INDEX
# test lines of --gtest_list_tests are indented, suite lines are not
count() { "$tests" --gtest_list_tests --gtest_filter="$1" | grep -c '^  '; }
fail_list() { echo "::error::game_tests --gtest_list_tests failed or a part listed no test"; exit 1; }
all=$(count '*') || fail_list
sum=0
listed=
for p in $distinct_filters; do
  n=$(count "${filters[$p]}") || fail_list
  sum=$((sum + n))
  listed+="${listed:+ + }$p $n"
done
echo "tests listed: $all = $listed; this step: $part (--gtest_filter=$filter)"
if [ "$sum" -ne "$all" ]; then echo "::error::the 15 distinct filters do not add up to the $all listed tests"; exit 1; fi
# Sharded indices must be exactly 0,1 for rest3 and 0,1,2 for s0a, each once.
rest3_indices=(); s0a_indices=()
for p in $parts; do
  case "${part_filter[$p]}" in
    rest3) rest3_indices+=("${part_index[$p]}") ;;
    s0a) s0a_indices+=("${part_index[$p]}") ;;
  esac
done
if [ "${#rest3_indices[@]}" -ne 2 ] || [ "${rest3_indices[*]}" != "0 1" ]; then
  echo "::error::rest3 shard indices must be exactly 0 1, each once (got: ${rest3_indices[*]:-none})"; exit 1
fi
if [ "${#s0a_indices[@]}" -ne 3 ] || [ "${s0a_indices[*]}" != "0 1 2" ]; then
  echo "::error::s0a shard indices must be exactly 0 1 2, each once (got: ${s0a_indices[*]:-none})"; exit 1
fi
mkdir -p "${RUN:?}"
log="$RUN/game_tests-$part.log"
if [[ -n ${part_total[$part]+x} ]]; then
  export GTEST_TOTAL_SHARDS="${part_total[$part]}" GTEST_SHARD_INDEX="${part_index[$part]}"
fi
timeout 840 "$tests" --gtest_filter="$filter" > "$log" 2>&1
rc=$?
grep -E '^\[  (PASSED|FAILED)  \]|tests? ran' "$log" | tail -5
grep '^global-leak:' "$log" || true
echo "slowest tests:"
grep -E '^\[       OK \] .* \([0-9]+ ms\)$' "$log" | sed -E 's/.*\] (.*) \(([0-9]+) ms\)$/\2 ms  \1/' | sort -rn | head -10
if [ "$rc" -ne 0 ]; then
  [ "$rc" -eq 124 ] && echo "game_tests ($part) hit the 840 s limit; last test started:" && grep -E '^\[ RUN      \]' "$log" | tail -1
  grep -E '^\[  FAILED  \]' "$log" | head -20
  grep -A8 -E ': Failure$' "$log" | head -60
  tail -40 "$log"
  exit "$rc"
fi
