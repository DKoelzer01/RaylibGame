#!/bin/bash
# Pins: raylib / tracy / googletest are fetched by commit SHA (not tag) and the DL cache
# covers all four FetchContent sources. Grep-based only; fetch_deps --cmake is offline.
set -u
REPO="$(cd "$(dirname "$0")/../.." && pwd)"
failures=0
cases=0

check() { # description, then a command that exits 0 on success
    local desc="$1"; shift
    cases=$((cases + 1))
    if ! "$@"; then
        failures=$((failures + 1))
        echo "FAIL: $desc"
    fi
}

check "raylib pinned by SHA" grep -q 'GIT_TAG c1ab645ca298a2801097931d1079b10ff7eb9df8' "$REPO/CMakeLists.txt"
check "tracy pinned by SHA" grep -q 'GIT_TAG 5d542dc09f3d9378d005092a4ad446bd405f819a' "$REPO/CMakeLists.txt"
check "googletest pinned by SHA" grep -q 'GIT_TAG b514bdc898e2951020cbdca1304b75f5950d1f59' "$REPO/CMakeLists.txt"
check "no GIT_SHALLOW lines remain" test "$(grep -c 'GIT_SHALLOW' "$REPO/CMakeLists.txt" || true)" = "0"

tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
cmake_args="$(bash "$REPO/tools/ci/fetch_deps.sh" --cmake "$tmp")"
check "--cmake emits raylib source dir" grep -q -- '-DFETCHCONTENT_SOURCE_DIR_RAYLIB=' <<< "$cmake_args"
check "--cmake emits googletest source dir" grep -q -- '-DFETCHCONTENT_SOURCE_DIR_GOOGLETEST=' <<< "$cmake_args"
check "--cmake emits tracy source dir" grep -q -- '-DFETCHCONTENT_SOURCE_DIR_TRACY=' <<< "$cmake_args"
check "--cmake emits opus source dir" grep -q -- '-DFETCHCONTENT_SOURCE_DIR_OPUS=' <<< "$cmake_args"

check "build_linux uses fetch_deps --cmake" grep -q -- '--cmake' "$REPO/tools/build_linux.sh"
check "build_linux has no opus-only restriction" test "$(grep -c 'FETCH_DEPS_NAMES=opus' "$REPO/tools/build_linux.sh" || true)" = "0"

echo "test_pinned_deps: $cases cases, $failures failures"
exit "$failures"
