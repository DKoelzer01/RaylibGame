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
  && [ "$(wc -l < "$pack/manifest.txt")" -eq 4 ] \
  && grep -Eq '^base base-model-q4\.rbm [0-9a-f]{64}$' "$pack/manifest.txt" \
  && [ "$(awk 'NR==1 {print $3}' "$pack/manifest.txt")" = "$(sha256sum "$pack/base-model-q4.rbm" | awk '{print $1}')" ] \
  && grep -Eq '^file LICENSE [0-9a-f]{64}$' "$pack/manifest.txt" \
  && grep -Eq '^file NOTICE [0-9a-f]{64}$' "$pack/manifest.txt" \
  && grep -Eq '^file PROVENANCE\.txt [0-9a-f]{64}$' "$pack/manifest.txt" \
  && [ "$(awk 'NR==2 {print $3}' "$pack/manifest.txt")" = "$(sha256sum "$pack/LICENSE" | awk '{print $1}')" ] \
  && [ "$(awk 'NR==3 {print $3}' "$pack/manifest.txt")" = "$(sha256sum "$pack/NOTICE" | awk '{print $1}')" ] \
  && [ "$(awk 'NR==4 {print $3}' "$pack/manifest.txt")" = "$(sha256sum "$pack/PROVENANCE.txt" | awk '{print $1}')" ]; then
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

# Case 5: whitespace basename fails and leaves no pack dir.
cases=$((cases + 1))
ws_model="$tmp/bad name.rbm"
printf 'fake weights data\n' > "$ws_model"
pack_ws="$tmp/pack-ws"
if bash "$BUILD_PACK" "$ws_model" "$licence_dir" "$pack_ws" >/dev/null 2>&1; then
  echo "FAIL whitespace-basename (should have failed)"
  fails=$((fails + 1))
elif [ -e "$pack_ws" ] || [ -L "$pack_ws" ]; then
  echo "FAIL whitespace-basename (pack dir created)"
  fails=$((fails + 1))
else
  echo "ok   whitespace-basename"
fi

# Case 6: backslash basename fails and leaves no pack dir.
cases=$((cases + 1))
bs_model="$tmp/bad\name.rbm"
printf 'fake weights data\n' > "$bs_model"
pack_bs="$tmp/pack-bs"
if bash "$BUILD_PACK" "$bs_model" "$licence_dir" "$pack_bs" >/dev/null 2>&1; then
  echo "FAIL backslash-basename (should have failed)"
  fails=$((fails + 1))
elif [ -e "$pack_bs" ] || [ -L "$pack_bs" ]; then
  echo "FAIL backslash-basename (pack dir created)"
  fails=$((fails + 1))
else
  echo "ok   backslash-basename"
fi

# Case 7: backslash in pack path succeeds and manifest hash matches.
cases=$((cases + 1))
pack_bs_path="$tmp/pack\dir"
if bash "$BUILD_PACK" "$model" "$licence_dir" "$pack_bs_path" >/dev/null 2>&1 \
  && [ -f "$pack_bs_path/manifest.txt" ] \
  && [ "$(awk 'NR==1 {print $3}' "$pack_bs_path/manifest.txt")" = "$(sha256sum < "$pack_bs_path/base-model-q4.rbm" | awk '{print $1}')" ] \
  && grep -Eq '^base base-model-q4\.rbm [0-9a-f]{64}$' "$pack_bs_path/manifest.txt"; then
  echo "ok   backslash-pack-path"
else
  echo "FAIL backslash-pack-path"
  fails=$((fails + 1))
fi

# Case 8: failure after mkdir (fake cp exits 1) removes the pack dir.
cases=$((cases + 1))
fake_bin="$tmp/fake-bin"
mkdir -p "$fake_bin"
printf '#!/bin/sh\nexit 1\n' > "$fake_bin/cp"
chmod +x "$fake_bin/cp"
pack_fail="$tmp/pack-fail"
if PATH="$fake_bin:$PATH" bash "$BUILD_PACK" "$model" "$licence_dir" "$pack_fail" >/dev/null 2>&1; then
  echo "FAIL failure-after-mkdir (should have failed)"
  fails=$((fails + 1))
elif [ -e "$pack_fail" ] || [ -L "$pack_fail" ]; then
  echo "FAIL failure-after-mkdir (pack dir remains)"
  fails=$((fails + 1))
else
  echo "ok   failure-after-mkdir"
fi

# Case 9: licence dir without NOTICE fails and leaves no pack dir.
cases=$((cases + 1))
licence_no_notice="$tmp/licence-no-notice"
mkdir -p "$licence_no_notice"
cp "$licence_dir/LICENSE" "$licence_no_notice/LICENSE"
cp "$licence_dir/PROVENANCE.txt" "$licence_no_notice/PROVENANCE.txt"
pack_no_notice="$tmp/pack-no-notice"
if bash "$BUILD_PACK" "$model" "$licence_no_notice" "$pack_no_notice" >/dev/null 2>&1; then
  echo "FAIL missing-notice (should have failed)"
  fails=$((fails + 1))
elif [ -e "$pack_no_notice" ] || [ -L "$pack_no_notice" ]; then
  echo "FAIL missing-notice (pack dir created)"
  fails=$((fails + 1))
else
  echo "ok   missing-notice"
fi

# Case 10: failing sha256sum (fake on PATH) fails and removes the pack dir.
cases=$((cases + 1))
fake_hash_bin="$tmp/fake-hash-bin"
mkdir -p "$fake_hash_bin"
printf '#!/bin/sh\nexit 1\n' > "$fake_hash_bin/sha256sum"
chmod +x "$fake_hash_bin/sha256sum"
pack_hash_fail="$tmp/pack-hash-fail"
if PATH="$fake_hash_bin:$PATH" bash "$BUILD_PACK" "$model" "$licence_dir" "$pack_hash_fail" >/dev/null 2>&1; then
  echo "FAIL hash-failure (should have failed)"
  fails=$((fails + 1))
elif [ -e "$pack_hash_fail" ] || [ -L "$pack_hash_fail" ]; then
  echo "FAIL hash-failure (pack dir remains)"
  fails=$((fails + 1))
else
  echo "ok   hash-failure"
fi

echo "test_build_pack: $cases cases, $fails failures"
exit $fails
