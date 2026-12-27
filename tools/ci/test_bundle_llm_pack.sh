#!/usr/bin/env bash
set -u

REPO="$(cd "$(dirname "$0")/../.." && pwd)"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

fails=0
cases=0

# run_cfg <dir> <args...>
# Configures cmake. USE_SYSTEM_RAYLIB=ON keeps configure offline but the imported target fails at generate
# time if RAYLIB_PATH points nowhere real, so we create the minimal layout cmake expects.
run_cfg() {
  local dir="$1"
  shift
  local log="$dir/cmake.log"
  mkdir -p "$dir"
  mkdir -p "$tmp/noraylib/src"
  # The imported target only needs the include dir to exist; a stub lib is enough for generate.
  : > "$tmp/noraylib/src/libraylib.a"
  cmake -S "$REPO" -B "$dir" \
    -DUSE_SYSTEM_RAYLIB=ON \
    -DRAYLIB_PATH="$tmp/noraylib" \
    -DRAYLIBGAME_UNIT_TESTS=OFF \
    -DRAYLIBGAME_FAST_BUILD=ON \
    "$@" > "$log" 2>&1
  return $?
}

# mk_pack <dir>
# Creates a minimal weights pack directory with all required files.
mk_pack() {
  local dir="$1"
  mkdir -p "$dir"
  printf 'fake weights data\n' > "$dir/base-model-q4.rbm"
  printf 'schema 1\nbase base-model-q4.rbm deadbeef\n' > "$dir/manifest.txt"
  printf 'MIT License\n' > "$dir/LICENSE"
  printf 'Copyright notice\n' > "$dir/NOTICE"
  printf 'Provenance info\n' > "$dir/PROVENANCE.txt"
}

# Case 1: bundle-on-good (option ON + valid pack -> exit 0)
cases=$((cases + 1))
pack1="$tmp/pack1"
mk_pack "$pack1"
cfg1="$tmp/cfg1"
if run_cfg "$cfg1" -DRAYLIBGAME_BUNDLE_LLM_PACK=ON -DRAYLIBGAME_LLM_PACK_DIR="$pack1" -DGAME_OUTPUT_DIR="$tmp/out1"; then
  missing=""
  for f in manifest.txt base-model-q4.rbm LICENSE NOTICE PROVENANCE.txt; do
    if [ ! -f "$tmp/out1/models/$f" ]; then missing="$missing $f"; fi
  done
  if [ -z "$missing" ]; then
    echo "ok   bundle-on-good"
  else
    echo "FAIL bundle-on-good (missing in out1/models:$missing)"
    fails=$((fails + 1))
  fi
else
  echo "FAIL bundle-on-good (exit code)"
  fails=$((fails + 1))
fi

# Case 2: bundle-dir-missing (option ON + non-existent dir -> exit !=0, log has "RAYLIBGAME_LLM_PACK_DIR")
cases=$((cases + 1))
cfg2="$tmp/cfg2"
if run_cfg "$cfg2" -DRAYLIBGAME_BUNDLE_LLM_PACK=ON -DRAYLIBGAME_LLM_PACK_DIR="$tmp/nodir"; then
  echo "FAIL bundle-dir-missing (should have failed)"
  fails=$((fails + 1))
else
  if grep -q "RAYLIBGAME_LLM_PACK_DIR" "$cfg2/cmake.log"; then
    echo "ok   bundle-dir-missing"
  else
    echo "FAIL bundle-dir-missing (log missing RAYLIBGAME_LLM_PACK_DIR)"
    fails=$((fails + 1))
  fi
fi

# Case 3: bundle-file-missing (option ON + pack minus NOTICE -> exit !=0, log has "NOTICE")
cases=$((cases + 1))
pack3="$tmp/pack3"
mk_pack "$pack3"
rm "$pack3/NOTICE"
cfg3="$tmp/cfg3"
if run_cfg "$cfg3" -DRAYLIBGAME_BUNDLE_LLM_PACK=ON -DRAYLIBGAME_LLM_PACK_DIR="$pack3"; then
  echo "FAIL bundle-file-missing (should have failed)"
  fails=$((fails + 1))
else
  if grep -q "NOTICE" "$cfg3/cmake.log"; then
    echo "ok   bundle-file-missing"
  else
    echo "FAIL bundle-file-missing (log missing NOTICE)"
    fails=$((fails + 1))
  fi
fi

# Case 4: bundle-off-ignored (option OFF + non-existent dir -> exit 0)
cases=$((cases + 1))
cfg4="$tmp/cfg4"
if run_cfg "$cfg4" -DRAYLIBGAME_BUNDLE_LLM_PACK=OFF -DRAYLIBGAME_LLM_PACK_DIR="$tmp/nodir"; then
  echo "ok   bundle-off-ignored"
else
  echo "FAIL bundle-off-ignored (exit code)"
  fails=$((fails + 1))
fi

echo "test_bundle_llm_pack: $cases cases, $fails failures"
exit $fails
