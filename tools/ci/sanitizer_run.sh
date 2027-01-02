#!/usr/bin/env bash
# (#3589) Nightly sanitizer run: build game_tests_san (ASan+UBSan, #3526) and run it
# with CI options. Exits non-zero when the suite fails or UBSan reports anything. Modelled on
# tools/ci/release_build_check.sh.
set -euo pipefail

stamp() { date '+%Y-%m-%d %H:%M:%S %z'; }

BUILD_DIR="${SAN_BUILD_DIR:-build/ci-san}"
JOBS="${BUILD_JOBS:-$(nproc)}"
TEST_LOG="${SAN_LOG:-$BUILD_DIR/sanitizer.log}"

# (#3589) Half/part mode: when SAN_HALF is set, split the suite by cost with
# sanitizer_split.sh instead of GoogleTest sharding; the GTEST shard env is
# ignored in this mode.
HALF_MODE=0
SAN_HALF="${SAN_HALF:-}"
SAN_PART="${SAN_PART:-}"
SAN_PARTS="${SAN_PARTS:-}"
if [ -n "${SAN_HALF+x}" ] && [ -n "$SAN_HALF" ]; then
  HALF_MODE=1
  if ! [[ "$SAN_HALF" =~ ^[01]$ ]] || ! [[ "$SAN_PART" =~ ^[0-9]+$ ]] \
     || ! [[ "$SAN_PARTS" =~ ^[0-9]+$ ]] || [ "$SAN_PARTS" -lt 1 ] \
     || [ "$SAN_PART" -ge "$SAN_PARTS" ]; then
    echo "sanitizer: invalid half/part: SAN_HALF=$SAN_HALF SAN_PART=$SAN_PART SAN_PARTS=$SAN_PARTS" >&2
    exit 2
  fi
  echo "sanitizer: half $SAN_HALF of 2, part $SAN_PART of $SAN_PARTS"
  unset GTEST_TOTAL_SHARDS GTEST_SHARD_INDEX
fi

# Split the suite across CI matrix parts: each invocation runs one GoogleTest
# shard, so the parts together run every test exactly once. GoogleTest reads
# these from the environment.
TOTAL_SHARDS="${GTEST_TOTAL_SHARDS:-1}"
SHARD_INDEX="${GTEST_SHARD_INDEX:-0}"
if [ "$HALF_MODE" -eq 0 ]; then
  if ! [[ "$TOTAL_SHARDS" =~ ^[0-9]+$ ]] || ! [[ "$SHARD_INDEX" =~ ^[0-9]+$ ]] \
     || [ "$TOTAL_SHARDS" -lt 1 ] || [ "$SHARD_INDEX" -ge "$TOTAL_SHARDS" ]; then
    echo "sanitizer: invalid shard: GTEST_TOTAL_SHARDS=$TOTAL_SHARDS GTEST_SHARD_INDEX=$SHARD_INDEX" >&2
    exit 2
  fi
  export GTEST_TOTAL_SHARDS="$TOTAL_SHARDS" GTEST_SHARD_INDEX="$SHARD_INDEX"
  echo "sanitizer: shard $SHARD_INDEX of $TOTAL_SHARDS"
fi

# Build-only / run-only split: the binary is built once and shared across shards.
BUILD_ONLY=0
RUN_ONLY=0
for arg in "$@"; do
  case "$arg" in
    --build-only) BUILD_ONLY=1 ;;
    --run-only) RUN_ONLY=1 ;;
  esac
done

if [ "$RUN_ONLY" -eq 1 ]; then
  if [ ! -x "./$BUILD_DIR/bin/game_tests_san" ]; then
    echo "sanitizer: run-only: no binary at ./$BUILD_DIR/bin/game_tests_san" >&2
    exit 1
  fi
else

ARGS=(
  -S . -B "$BUILD_DIR"
  -G "Unix Makefiles"
  -DCMAKE_BUILD_TYPE=Release
  -DRAYLIBGAME_HEADLESS=ON
  -DGAME_OUTPUT_DIR="$PWD/$BUILD_DIR/bin"
)
# Reuse the warm raylib/googletest checkouts of the package job's build folder when there.
if [ -d "${OUT:-}/build/_deps/raylib-src" ] && [ -d "${OUT:-}/build/_deps/googletest-src" ]; then
  ARGS+=("-DFETCHCONTENT_SOURCE_DIR_RAYLIB=$OUT/build/_deps/raylib-src"
         "-DFETCHCONTENT_SOURCE_DIR_GOOGLETEST=$OUT/build/_deps/googletest-src")
fi
echo "sanitizer: build start $(stamp)"
cmake "${ARGS[@]}"
nice -n 10 cmake --build "$BUILD_DIR" -j "$JOBS" --target game_tests_san
echo "sanitizer: build end $(stamp)"
if [ "$BUILD_ONLY" -eq 1 ]; then
  exit 0
fi
fi

export ASAN_OPTIONS="halt_on_error=1:print_stacktrace=1"
# (#6018) UBSan reports every finding in the main run and carries on, so the nightly log lists them all.
# Death-test and golden child processes still halt, so only the first finding per child shows per night. A recovered finding
# leaves the exit code at 0: the verdict below also reads the log.
export UBSAN_OPTIONS="halt_on_error=0:print_stacktrace=1"

# (#3589) Skip known-failing gtests: the gtest-style Suite.Name lines of
# tools/ci/known_failures.txt (comments and scenario/log lines are skipped), so
# the ASan suite is not red on tracked failures.
KNOWN_FILE="tools/ci/known_failures.txt"
EXCLUDE=()
if [ -f "$KNOWN_FILE" ]; then
  while IFS= read -r line || [ -n "$line" ]; do
    case "$line" in ''|'#'*) continue ;; esac
    pat="${line%%|*}"
    pat="${pat#"${pat%%[![:space:]]*}"}"
    pat="${pat%"${pat##*[![:space:]]}"}"
    if [[ "$pat" =~ ^[A-Za-z0-9_/]+\.[A-Za-z0-9_/]+$ ]]; then
      EXCLUDE+=("$pat")
    fi
  done < "$KNOWN_FILE"
fi
FILTER="*"
if [ "${#EXCLUDE[@]}" -gt 0 ]; then
  mapfile -t EXCLUDE < <(printf '%s\n' "${EXCLUDE[@]}" | awk '!seen[$0]++')
  FILTER="*-$(IFS=:; echo "${EXCLUDE[*]}")"
fi
echo "sanitizer: excluding ${#EXCLUDE[@]} known gtest(s): $FILTER"

if [ "$HALF_MODE" -eq 1 ]; then
  # List tests under FILTER, then take only this half/part's share by cost.
  LIST_FILE=$(mktemp)
  trap 'rm -f "$LIST_FILE"' EXIT
  nice -n 10 "./$BUILD_DIR/bin/game_tests_san" --gtest_list_tests --gtest_filter="$FILTER" 2>/dev/null \
    | awk '/^[A-Za-z0-9_/]+\.([[:space:]]+#.*)?$/ { suite = $1; sub(/\.$/, "", suite); next } /^  / { if ($1 != "") { t = $1; sub(/\.$/, "", t); print suite "." t } }' > "$LIST_FILE"
  PART_FILTER=$(bash "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/sanitizer_split.sh" --list "$LIST_FILE" --costs "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/sanitizer_costs.txt" --parts "$SAN_PARTS" --half "$SAN_HALF" --part "$SAN_PART")
  if [ -z "$PART_FILTER" ]; then
    test_count=0
  else
    test_count=$(printf '%s' "$PART_FILTER" | awk -F: '{ c = 0; for (i = 1; i <= NF; i++) if ($i !~ /DISABLED_/) c++; print c }')
  fi
  echo "sanitizer: half $SAN_HALF part $SAN_PART: $test_count test(s)"
  rc=0
  echo "sanitizer: tests start $(stamp)"
  # Inner timeout (55 min) stays below the 60-min job timeout so a cut-off run
  # is reported as NO VERDICT instead of being killed by the job.
  timeout "${SAN_INNER_TIMEOUT:-3300}" nice -n 10 "./$BUILD_DIR/bin/game_tests_san" --gtest_filter="$PART_FILTER" 2>&1 | tee "$TEST_LOG" || rc=$?
  echo "sanitizer: tests end $(stamp)"
  echo "sanitizer run: game_tests_san exit $rc (log: $TEST_LOG)"
  done_count=$(awk '{ if ($0 ~ /^\[       OK \]|^\[  FAILED  \]|^\[  SKIPPED \]/) { sub(/,$/, "", $4); if ($4 ~ /^[A-Za-z0-9_/]+\.[A-Za-z0-9_/]+$/ && $4 !~ /DISABLED_/ && !seen[$4]++) count++ } } END { print count + 0 }' "$TEST_LOG" || true)
  if [ "$rc" -eq 124 ] || { [ "$rc" -eq 0 ] && { [ "$test_count" -eq 0 ] || [ "$done_count" -lt "$test_count" ] || ! grep -q '^\[==========\] .* ran' "$TEST_LOG"; }; }; then
    # Timed out (or cut off before the summary): the part did not finish, so
    # there is no verdict on the tests that did not run.
    echo "sanitizer: NO VERDICT half $SAN_HALF part $SAN_PART: ran $done_count of $test_count, $((test_count - done_count)) did not run"
    if [ "$rc" -eq 0 ]; then rc=1; fi
  elif [ "$rc" -ne 0 ] || grep -qaE 'AddressSanitizer|LeakSanitizer|runtime error:' "$TEST_LOG"; then
    # A sanitizer abort is a failure, not a missing verdict: the run stopped
    # because a test failed.
    echo "sanitizer: FAIL half $SAN_HALF part $SAN_PART: $done_count of $test_count completed"
    if [ "$rc" -eq 0 ]; then rc=1; fi
  else
    echo "sanitizer: done $done_count of $test_count (half $SAN_HALF part $SAN_PART)"
  fi
else
  test_count=$(nice -n 10 "./$BUILD_DIR/bin/game_tests_san" --gtest_list_tests --gtest_filter="$FILTER" 2>/dev/null | grep -c '^  ' || true)
  echo "sanitizer: shard $SHARD_INDEX of $TOTAL_SHARDS: $test_count test(s) in the suite before sharding"
  rc=0
  echo "sanitizer: tests start $(stamp)"
  nice -n 10 "./$BUILD_DIR/bin/game_tests_san" --gtest_filter="$FILTER" 2>&1 | tee "$TEST_LOG" || rc=$?
  echo "sanitizer: tests end $(stamp)"
  echo "sanitizer run: game_tests_san exit $rc (log: $TEST_LOG)"
fi

# (#6018) These tests run their statement in a child process, and gtest keeps a child's stderr unless the test
# fails: a recovered finding there would not reach the log. Run them once more with UBSan halting.
# The re-run runs only on half 0, part 0 (every second night) in half mode, and only on shard 0 otherwise.
if [ "$HALF_MODE" -eq 1 ]; then
  CHILD_RE_RUN=0
  if [ "$SAN_HALF" -eq 0 ] && [ "$SAN_PART" -eq 0 ]; then CHILD_RE_RUN=1; fi
elif [ "$SHARD_INDEX" -eq 0 ]; then
  CHILD_RE_RUN=1
else
  CHILD_RE_RUN=0
fi
if [ "$CHILD_RE_RUN" -eq 1 ]; then
  CHILD_TESTS="*DeathTest.*:Voxel.BakedGroundMatchesOneGoldenOnEveryPlatform"
  if [ "${#EXCLUDE[@]}" -gt 0 ]; then
    CHILD_TESTS+="-$(IFS=:; echo "${EXCLUDE[*]}")"
  fi
  crc=0
  echo "sanitizer: child-process tests start $(stamp)"
  UBSAN_OPTIONS="halt_on_error=1:print_stacktrace=1" GTEST_TOTAL_SHARDS=1 GTEST_SHARD_INDEX=0 nice -n 10 "./$BUILD_DIR/bin/game_tests_san" --gtest_filter="$CHILD_TESTS" 2>&1 | tee -a "$TEST_LOG" || crc=$?
  echo "sanitizer: child-process tests end $(stamp)"
  echo "sanitizer run: child-process tests exit $crc"
  if [ "$rc" -eq 0 ]; then rc=$crc; fi
fi

findings=$(grep -ac 'runtime error:' "$TEST_LOG" || true)
if [ "$findings" != 0 ]; then
  echo "sanitizer run: FAILED, $findings 'runtime error:' line(s) in $TEST_LOG:"
  grep -a 'runtime error:' "$TEST_LOG"
  if [ "$rc" -eq 0 ]; then rc=1; fi
fi
exit "$rc"
