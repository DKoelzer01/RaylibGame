#!/usr/bin/env bash
set -u

REPO="$(cd "$(dirname "$0")/../.." && pwd)"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

fails=0
cases=0
BUILD_PACK="$REPO/tools/llm/build_pack.sh"

# Fixtures: stub model and licence files.
model="$tmp/base-model-q4.rbm"
licence_dir="$tmp/licence"
mkdir -p "$licence_dir"
printf 'fake weights data\n' > "$model"
printf 'MIT License\n' > "$licence_dir/LICENSE"
printf 'Copyright notice\n' > "$licence_dir/NOTICE"
printf 'Provenance info\n' > "$licence_dir/PROVENANCE.txt"

# Case 1: good run
cases=$((cases + 1))
pack="$tmp/pack"
if bash "$BUILD_PACK" "$model" "$licence_dir" "$pack" >/dev/null 2>&1 \
  && [ -f "$pack/base-model-q4.rbm" ] && [ -f "$pack/manifest.txt" ] \
  && [ -f "$pack/LICENSE" ] && [ -f "$pack/NOTICE" ] && [ -f "$pack/PROVENANCE.txt" ] \
  && cmp -s "$licence_dir/LICENSE" "$pack/LICENSE" \
  && cmp -s "$licence_dir/NOTICE" "$pack/NOTICE" \
  && cmp -s "$licence_dir/PROVENANCE.txt" "$pack/PROVENANCE.txt" \
  && [ "$(wc -l < "$pack/manifest.txt")" -eq 1 ] \
  && grep -Eq '^base base-model-q4\.rbm [0-9a-f]{64}$' "$pack/manifest.txt" \
  && [ "$(awk '{print $3}' "$pack/manifest.txt")" = "$(sha256sum "$pack/base-model-q4.rbm" | awk '{print $1}')" ]; then
  echo "ok   good-run"
else
  echo "FAIL good-run"
  fails=$((fails + 1))
fi

# Case 2: CMake bundle validation accepts the pack (offline, like test_bundle_llm_pack.sh).
cases=$((cases + 1))
cfg="$tmp/cfg"
mkdir -p "$cfg"
mkdir -p "$tmp/noraylib/src"
: > "$tmp/noraylib/src/libraylib.a"
if cmake -S "$REPO" -B "$cfg" \
    -DUSE_SYSTEM_RAYLIB=ON \
    -DRAYLIB_PATH="$tmp/noraylib" \
    -DRAYLIBGAME_UNIT_TESTS=OFF \
    -DRAYLIBGAME_FAST_BUILD=ON \
    -DRAYLIBGAME_BUNDLE_LLM_PACK=ON \
    -DRAYLIBGAME_LLM_PACK_DIR="$pack" > "$cfg/cmake.log" 2>&1; then
  echo "ok   cmake-bundle"
else
  echo "FAIL cmake-bundle"
  fails=$((fails + 1))
fi

# Case 3: second run into the same pack dir fails.
cases=$((cases + 1))
if bash "$BUILD_PACK" "$model" "$licence_dir" "$pack" >/dev/null 2>&1; then
  echo "FAIL second-run (should have failed)"
  fails=$((fails + 1))
else
  echo "ok   second-run"
fi

# Case 4: missing LICENSE fails and leaves no pack dir.
cases=$((cases + 1))
licence_bad="$tmp/licence-bad"
mkdir -p "$licence_bad"
cp "$licence_dir/NOTICE" "$licence_bad/NOTICE"
cp "$licence_dir/PROVENANCE.txt" "$licence_bad/PROVENANCE.txt"
pack_bad="$tmp/pack-bad"
if bash "$BUILD_PACK" "$model" "$licence_bad" "$pack_bad" >/dev/null 2>&1; then
  echo "FAIL missing-license (should have failed)"
  fails=$((fails + 1))
elif [ -e "$pack_bad" ] || [ -L "$pack_bad" ]; then
  echo "FAIL missing-license (pack dir created)"
  fails=$((fails + 1))
else
  echo "ok   missing-license"
fi

echo "test_build_pack: $cases cases, $fails failures"
exit $fails
