#!/usr/bin/env bash
# (#3589) Nightly sanitizer run: build game_tests_san (ASan+UBSan, #3526) and run it
# with CI options. Exits non-zero when the suite fails or UBSan reports anything. Modelled on
# tools/ci/release_build_check.sh.
set -euo pipefail

stamp() { date '+%Y-%m-%d %H:%M:%S %z'; }

BUILD_DIR="${SAN_BUILD_DIR:-build/ci-san}"
JOBS="${BUILD_JOBS:-$(nproc)}"
TEST_LOG="${SAN_LOG:-$BUILD_DIR/sanitizer.log}"

# Split the suite across CI matrix parts: each invocation runs one GoogleTest
# shard, so the parts together run every test exactly once. GoogleTest reads
# these from the environment.
TOTAL_SHARDS="${GTEST_TOTAL_SHARDS:-1}"
SHARD_INDEX="${GTEST_SHARD_INDEX:-0}"
if ! [[ "$TOTAL_SHARDS" =~ ^[0-9]+$ ]] || ! [[ "$SHARD_INDEX" =~ ^[0-9]+$ ]] \
   || [ "$TOTAL_SHARDS" -lt 1 ] || [ "$SHARD_INDEX" -ge "$TOTAL_SHARDS" ]; then
  echo "sanitizer: invalid shard: GTEST_TOTAL_SHARDS=$TOTAL_SHARDS GTEST_SHARD_INDEX=$SHARD_INDEX" >&2
  exit 2
fi
export GTEST_TOTAL_SHARDS="$TOTAL_SHARDS" GTEST_SHARD_INDEX="$SHARD_INDEX"
echo "sanitizer: shard $SHARD_INDEX of $TOTAL_SHARDS"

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
    if [[ "$pat" =~ ^[A-Za-z0-9_]+\.[A-Za-z0-9_]+$ ]]; then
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

test_count=$(nice -n 10 "./$BUILD_DIR/bin/game_tests_san" --gtest_list_tests --gtest_filter="$FILTER" --gtest_shard_index="$SHARD_INDEX" --gtest_total_shards="$TOTAL_SHARDS" 2>/dev/null | grep -c '^  ' || true)
echo "sanitizer: shard $SHARD_INDEX of $TOTAL_SHARDS: $test_count test(s) to run"
rc=0
echo "sanitizer: tests start $(stamp)"
nice -n 10 "./$BUILD_DIR/bin/game_tests_san" --gtest_filter="$FILTER" 2>&1 | tee "$TEST_LOG" || rc=$?
echo "sanitizer: tests end $(stamp)"
echo "sanitizer run: game_tests_san exit $rc (log: $TEST_LOG)"

# (#6018) These tests run their statement in a child process, and gtest keeps a child's stderr unless the test
# fails: a recovered finding there would not reach the log. Run them once more with UBSan halting.
# Only shard 0 runs this re-run, so the child-process tests run once per night.
if [ "$SHARD_INDEX" -eq 0 ]; then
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
