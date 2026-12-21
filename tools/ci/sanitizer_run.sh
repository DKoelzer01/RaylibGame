#!/usr/bin/env bash
# (#3589) Nightly sanitizer run: build game_tests_san (ASan+UBSan, #3526) and run it
# with CI options. Exits non-zero when the suite fails. Modelled on tools/ci/release_build_check.sh.
set -euo pipefail

BUILD_DIR="${SAN_BUILD_DIR:-build/ci-san}"
JOBS="${BUILD_JOBS:-$(nproc)}"
TEST_LOG="${SAN_LOG:-$BUILD_DIR/sanitizer.log}"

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
cmake "${ARGS[@]}"
nice -n 10 cmake --build "$BUILD_DIR" -j "$JOBS" --target game_tests_san

export ASAN_OPTIONS="halt_on_error=1:print_stacktrace=1"
export UBSAN_OPTIONS="halt_on_error=1:print_stacktrace=1"

rc=0
nice -n 10 "./$BUILD_DIR/bin/game_tests_san" --gtest_brief=1 2>&1 | tee "$TEST_LOG" || rc=${PIPESTATUS[0]}
echo "sanitizer run: game_tests_san exit $rc (log: $TEST_LOG)"
exit "$rc"
