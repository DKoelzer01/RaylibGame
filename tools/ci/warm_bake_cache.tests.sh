#!/bin/bash
# bash tools/ci/warm_bake_cache.tests.sh   exit 0 = every case behaved
set -u
fail=0
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

SCRIPT="tools/ci/warm_bake_cache.sh"

# Case 1: no cache anywhere — exit 0, no bench.sav.erosion in dest.
c1_root="$tmp/c1/root"
c1_dest="$tmp/c1/dest"
mkdir -p "$c1_root"
bash "$SCRIPT" "$c1_root" "$c1_dest" >/dev/null 2>&1
if [ ! -f "$c1_dest/bench.sav.erosion" ]; then
  : # good — no cache, no dest file
else
  echo "case no-cache: dest should not contain bench.sav.erosion"
  fail=1
fi
# Check exit code was 0 (set -u above would catch non-zero)
bash "$SCRIPT" "$c1_root" "$c1_dest" >/dev/null 2>&1 || {
  echo "case no-cache: expected exit 0"
  fail=1
}

# Case 2: one cache — copied into dest with the same content.
c2_root="$tmp/c2/root"
c2_dest="$tmp/c2/dest"
mkdir -p "$c2_root/slot1/run/saves"
echo "erosion-data-1" > "$c2_root/slot1/run/saves/bench.sav.erosion"
touch -d "2024-01-01 00:00:00" "$c2_root/slot1/run/saves/bench.sav.erosion"
bash "$SCRIPT" "$c2_root" "$c2_dest" >/dev/null 2>&1 || {
  echo "case one-cache: expected exit 0"
  fail=1
}
if [ ! -f "$c2_dest/bench.sav.erosion" ]; then
  echo "case one-cache: bench.sav.erosion missing in dest"
  fail=1
elif ! diff -q "$c2_root/slot1/run/saves/bench.sav.erosion" "$c2_dest/bench.sav.erosion" >/dev/null 2>&1; then
  echo "case one-cache: dest content differs from source"
  fail=1
fi

# Case 3: two caches — the newer (mtime) one wins.
c3_root="$tmp/c3/root"
c3_dest="$tmp/c3/dest"
mkdir -p "$c3_root/slot1/run/saves" "$c3_root/slot2/run/saves"
echo "older-data" > "$c3_root/slot1/run/saves/bench.sav.erosion"
echo "newer-data" > "$c3_root/slot2/run/saves/bench.sav.erosion"
touch -d "2024-01-01 00:00:00" "$c3_root/slot1/run/saves/bench.sav.erosion"
touch -d "2025-06-15 12:00:00" "$c3_root/slot2/run/saves/bench.sav.erosion"
bash "$SCRIPT" "$c3_root" "$c3_dest" >/dev/null 2>&1 || {
  echo "case two-cache: expected exit 0"
  fail=1
}
if [ ! -f "$c3_dest/bench.sav.erosion" ]; then
  echo "case two-cache: bench.sav.erosion missing in dest"
  fail=1
elif [ "$(cat "$c3_dest/bench.sav.erosion")" != "newer-data" ]; then
  echo "case two-cache: dest should have the newer content, got: $(cat "$c3_dest/bench.sav.erosion")"
  fail=1
fi

# Case 4: dest exists and is NEWER — dest content unchanged; every source file still exists (never deletes).
c4_root="$tmp/c4/root"
c4_dest="$tmp/c4/dest"
mkdir -p "$c4_root/slot1/run/saves" "$c4_dest"
echo "source-data" > "$c4_root/slot1/run/saves/bench.sav.erosion"
echo "dest-data-newer" > "$c4_dest/bench.sav.erosion"
touch -d "2024-01-01 00:00:00" "$c4_root/slot1/run/saves/bench.sav.erosion"
touch -d "2025-12-31 23:59:59" "$c4_dest/bench.sav.erosion"
bash "$SCRIPT" "$c4_root" "$c4_dest" >/dev/null 2>&1 || {
  echo "case dest-newer: expected exit 0"
  fail=1
}
if [ "$(cat "$c4_dest/bench.sav.erosion")" != "dest-data-newer" ]; then
  echo "case dest-newer: dest was overwritten (should keep newer dest)"
  fail=1
fi
if [ ! -f "$c4_root/slot1/run/saves/bench.sav.erosion" ]; then
  echo "case dest-newer: source file was deleted"
  fail=1
fi

# Case 5: dest exists and is OLDER — dest replaced by the source content.
c5_root="$tmp/c5/root"
c5_dest="$tmp/c5/dest"
mkdir -p "$c5_root/slot1/run/saves" "$c5_dest"
echo "source-data" > "$c5_root/slot1/run/saves/bench.sav.erosion"
echo "dest-data-older" > "$c5_dest/bench.sav.erosion"
touch -d "2025-06-01 12:00:00" "$c5_root/slot1/run/saves/bench.sav.erosion"
touch -d "2024-01-01 00:00:00" "$c5_dest/bench.sav.erosion"
bash "$SCRIPT" "$c5_root" "$c5_dest" >/dev/null 2>&1 || {
  echo "case dest-older: expected exit 0"
  fail=1
}
if [ ! -f "$c5_dest/bench.sav.erosion" ]; then
  echo "case dest-older: bench.sav.erosion missing in dest"
  fail=1
elif [ "$(cat "$c5_dest/bench.sav.erosion")" != "source-data" ]; then
  echo "case dest-older: dest was not replaced, got: $(cat "$c5_dest/bench.sav.erosion")"
  fail=1
fi

# Case 8: fresh-source — source mtime is under 120 s old, so it is skipped.
c8_root="$tmp/c8/root"
c8_dest="$tmp/c8/dest"
mkdir -p "$c8_root/slot1/run/saves"
echo "fresh-data" > "$c8_root/slot1/run/saves/bench.sav.erosion"
bash "$SCRIPT" "$c8_root" "$c8_dest" >/dev/null 2>&1 || {
  echo "case fresh-source: expected exit 0"
  fail=1
}
if [ -f "$c8_dest/bench.sav.erosion" ]; then
  echo "case fresh-source: dest should not contain bench.sav.erosion (source is too fresh)"
  fail=1
fi

# Case 9: atomic-copy — no temp file left in dest after successful copy.
c9_root="$tmp/c9/root"
c9_dest="$tmp/c9/dest"
mkdir -p "$c9_root/slot1/run/saves" "$c9_dest"
echo "source-data" > "$c9_root/slot1/run/saves/bench.sav.erosion"
echo "dest-data-older" > "$c9_dest/bench.sav.erosion"
touch -d "2025-06-01 12:00:00" "$c9_root/slot1/run/saves/bench.sav.erosion"
touch -d "2024-01-01 00:00:00" "$c9_dest/bench.sav.erosion"
bash "$SCRIPT" "$c9_root" "$c9_dest" >/dev/null 2>&1 || {
  echo "case atomic-copy: expected exit 0"
  fail=1
}
if [ "$(cat "$c9_dest/bench.sav.erosion")" != "source-data" ]; then
  echo "case atomic-copy: dest content should be source-data, got: $(cat "$c9_dest/bench.sav.erosion")"
  fail=1
fi
leftovers=$(ls -A "$c9_dest" | grep -v '^bench\.sav\.erosion$' || true)
if [ -n "$leftovers" ]; then
  echo "case atomic-copy: leftover files in dest: $leftovers"
  fail=1
fi

# Case 6: the workflow's drawing step gates the launch on wait_load.sh (grep the workflow for the exact command)
if ! grep -qF 'wait_load.sh" 8 "$WAIT_LOAD_S" -- bash "$GITHUB_WORKSPACE/tools/ci/gpu_lock.sh" shared 1200 -- "$OUT/bin/game"' .github/workflows/selfhosted.yml; then
  echo "case wait-load-gate: workflow missing wait_load.sh gate on the drawing step's gpu_lock call"
  fail=1
fi

# Case 7: the workflow calls warm_bake_cache.sh (grep the workflow for the script name)
if ! grep -qF 'warm_bake_cache.sh' .github/workflows/selfhosted.yml; then
  echo "case warm-bake-cache: workflow missing warm_bake_cache.sh call"
  fail=1
fi

exit $fail
