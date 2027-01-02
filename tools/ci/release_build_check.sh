#!/usr/bin/env bash
# (#3213) Nightly release test build check.
# The release build makes the weights manifest required (llm.cpp's WeightsInstallError gate;
# see CMakeLists.txt lines 23-26). The tests need RAYLIBGAME_LLM_ALLOW_NO_MANIFEST=1 because
# the synthetic-weights tests create no manifest or licence files.

set -euo pipefail
cd "$(dirname "$0")/../.."

BUILD_DIR="${RELEASE_BUILD_DIR:-build/ci-rel}"
JOBS="${BUILD_JOBS:-$(nproc)}"

# Base cmake arguments
ARGS=(
    -S . -B "$BUILD_DIR"
    -G "Unix Makefiles"
    -DCMAKE_BUILD_TYPE=Release
    -DRAYLIBGAME_HEADLESS=ON
    -DRAYLIBGAME_FAST_BUILD=ON
    -DRAYLIBGAME_UNIT_TESTS=ON
    -DRAYLIBGAME_RELEASE_BUILD=ON
    -DGAME_OUTPUT_DIR="$PWD/$BUILD_DIR/bin"
)

# ccache if available (speeds up rebuilds on CI)
if command -v ccache &>/dev/null; then
    ARGS+=(
        -DCMAKE_C_COMPILER_LAUNCHER=ccache
        -DCMAKE_CXX_COMPILER_LAUNCHER=ccache
    )
fi

# GNS (GameNetworkingSockets) support
GNS_DIR="${GNS_ROOT:-${OUT:-/nonexistent}/deps/gns/install}"
if [[ -f "$GNS_DIR/lib/libGameNetworkingSockets_s.a" && -f "$GNS_DIR/lib/libprotobuf.a" ]]; then
    ARGS+=(
        -DENABLE_GNS=ON
        -DGNS_ROOT="$GNS_DIR"
    )
fi

# Dependencies: either a pre-fetched DEPS_DIR or warm clones from build_linux.sh
if [[ -n "${DEPS_DIR:-}" ]]; then
    ARGS+=($(bash tools/ci/fetch_deps.sh --cmake "$DEPS_DIR"))
elif [[ -d "${OUT:-}/build/_deps/raylib-src" && -d "${OUT:-}/build/_deps/googletest-src" ]]; then
    ARGS+=(
        -DFETCHCONTENT_SOURCE_DIR_RAYLIB="$OUT/build/_deps/raylib-src"
        -DFETCHCONTENT_SOURCE_DIR_GOOGLETEST="$OUT/build/_deps/googletest-src"
    )
fi

# Configure
cmake "${ARGS[@]}"

# Build the test target (nice -n 10 to yield priority)
nice -n 10 cmake --build "$BUILD_DIR" -j "$JOBS" --target game_tests

# Run only Llm.*: RAYLIBGAME_RELEASE_BUILD changes only src/space/llm.cpp
# (kReleaseBuild in WeightsInstallError, LlmEngineLoad, Llm_WeightsStatus).
# Every other test already runs in the 18 split unit steps of the `package`
# job of this workflow (.github/workflows/selfhosted.yml), on the non-release
# build, so the full list here was duplicate coverage.
# Allow synthetic-weights tests to pass without manifest/licence files.
rc=0
TEST_LOG="$(mktemp)"
trap 'rm -f "$TEST_LOG"' EXIT
RAYLIBGAME_LLM_ALLOW_NO_MANIFEST=1 "./$BUILD_DIR/bin/game_tests" --gtest_brief=1 --gtest_filter='Llm.*' 2>&1 | tee "$TEST_LOG" || rc=${PIPESTATUS[0]}

if [[ "$rc" -eq 0 ]]; then
    echo "release_build_check: ok"
else
    # Show which tests failed so CI summaries are useful
    grep -E '^\[  (FAILED|PASSED)  \]' "$TEST_LOG" || true
    echo "release_build_check: FAIL"
fi

exit "$rc"
