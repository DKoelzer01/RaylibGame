#!/bin/bash
# Tests for tools/ci/unit_tests.sh (#5377): fake game_tests with positive/negative
# gtest filter semantics and shard selection, over a universe covering every suite.
set -uo pipefail
here=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
mkdir -p "$tmp/run"
export RUN="$tmp/run" FAKE_RECORD="$tmp/record"
: > "$FAKE_RECORD"

# Universe: Suite.Test, one per line. Covers every suite named in the filters.
universe=(
  Ipbf.A Ipbf.B
  Fluid.A Fluid.B
  StructShell.A StructShell.B
  Other.A Other.B
  S0Sites.A S0Sites.B S0Sites.C
  S0World.ARoofedDigUnderWaterLeavesItAbove S0World.Other S0World.More
  S0Cases.A S0Cases.B
  S0Other.A
  SweHybrid.SeamA SweHybrid.SeamB SweHybrid.DigBoxA SweHybrid.BoxRowChangeReprobed SweHybrid.EvalCacheMatchesFullEvaluate SweHybrid.Other
  SweScenes.A SweScenes.B
  SweFilm.A SweFilm.B
  Swe3Deep.A
  SweReach.A
  SweScenesAuto.A
  SweCapFallback.A
  SweColumns.A
  Swe3Share.A
  SweSites.A
  SweOther.A
)

# Fake $TESTS: implements --gtest_list_tests and run mode.
cat > "$tmp/game_tests" <<'FAKE'
#!/bin/bash
set -uo pipefail
universe=(
  Ipbf.A Ipbf.B
  Fluid.A Fluid.B
  StructShell.A StructShell.B
  Other.A Other.B
  S0Sites.A S0Sites.B S0Sites.C
  S0World.ARoofedDigUnderWaterLeavesItAbove S0World.Other S0World.More
  S0Cases.A S0Cases.B
  S0Other.A
  SweHybrid.SeamA SweHybrid.SeamB SweHybrid.DigBoxA SweHybrid.BoxRowChangeReprobed SweHybrid.EvalCacheMatchesFullEvaluate SweHybrid.Other
  SweScenes.A SweScenes.B
  SweFilm.A SweFilm.B
  Swe3Deep.A
  SweReach.A
  SweScenesAuto.A
  SweCapFallback.A
  SweColumns.A
  Swe3Share.A
  SweSites.A
  SweOther.A
)
filter='*'
list=0
for arg in "$@"; do
  case "$arg" in
    --gtest_list_tests) list=1 ;;
    --gtest_filter=*) filter=${arg#--gtest_filter=} ;;
  esac
done
# Positive patterns before `-`, then colon-joined negative patterns.
pos=${filter%%-*}; neg=
if [[ $filter == *-* ]]; then neg=${filter#*-}; fi
matches() {
  local name=$1 pat
  local ok=0
  IFS=':' read -ra pats <<< "$pos"
  for pat in "${pats[@]}"; do [[ $name == $pat ]] && ok=1; done
  [ $ok -eq 1 ] || return 1
  if [ -n "$neg" ]; then
    IFS=':' read -ra pats <<< "$neg"
    for pat in "${pats[@]}"; do [[ $name == $pat ]] && return 1; done
  fi
  return 0
}
if [ "$list" -eq 1 ]; then
  suite=
  for name in "${universe[@]}"; do
    matches "$name" || continue
    s=${name%%.*}
    if [ "$s" != "$suite" ]; then echo "$s."; suite=$s; fi
    echo "  ${name#*.}"
  done
  exit 0
fi
selected=()
i=0
for name in "${universe[@]}"; do
  matches "$name" || continue
  if [ -n "${GTEST_TOTAL_SHARDS:-}" ]; then
    [ $((i % GTEST_TOTAL_SHARDS)) -eq "${GTEST_SHARD_INDEX:-0}" ] && selected+=("$name")
  else
    selected+=("$name")
  fi
  i=$((i + 1))
done
printf '%s\n' "${selected[@]}" >> "${FAKE_RECORD:?}"
echo '[  PASSED  ]'
FAKE
chmod +x "$tmp/game_tests"
export TESTS="$tmp/game_tests"

parts='rest1 rest2 rest3-0 rest3-1 s0a-0 s0a-1 s0a-2 s0b s0b-roof s0b-world s0b-cases swe1-hot swe1 swe2 swe3 swe4 swe4-cap swe4-share'
for p in $parts; do
  if ! bash "$here/unit_tests.sh" "$p" > "$tmp/$p.out" 2>&1; then
    echo "FAIL: part $p exited non-zero"; cat "$tmp/$p.out"; exit 1
  fi
done
# Unknown part exits 2.
if bash "$here/unit_tests.sh" bogus > /dev/null 2>&1; then
  echo "FAIL: unknown part did not exit non-zero"; exit 1
fi
bash "$here/unit_tests.sh" bogus > /dev/null 2>&1; [ $? -eq 2 ] || { echo "FAIL: unknown part did not exit 2"; exit 1; }

# Recorded names must be exactly the universe, each once.
sort -o "$FAKE_RECORD.sorted" "$FAKE_RECORD"
printf '%s\n' "${universe[@]}" | sort > "$tmp/expected"
if ! cmp -s "$FAKE_RECORD.sorted" "$tmp/expected"; then
  echo "FAIL: recorded tests differ from universe"; diff "$tmp/expected" "$FAKE_RECORD.sorted" || true; exit 1
fi
[ "$(wc -l < "$FAKE_RECORD")" -eq "${#universe[@]}" ] || { echo "FAIL: wrong recorded count"; exit 1; }
echo PASS
