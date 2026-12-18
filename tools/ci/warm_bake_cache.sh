#!/usr/bin/env bash
# tools/ci/warm_bake_cache.sh <ci-persist-root> <dest-saves-dir>   (#3519)
# Copy the newest ci-persist/slot*/run/saves/bench.sav.erosion into <dest-saves-dir>/, only when
# dest is absent or older (mtime). Never deletes, never replaces a newer file. A stale copy is
# safe: the game re-bakes on a bake-version mismatch (#2300). Exits 0 when no cache exists.
set -eu
root="${1:?usage: warm_bake_cache.sh <ci-persist-root> <dest-saves-dir>}"
dest="${2:?usage: warm_bake_cache.sh <ci-persist-root> <dest-saves-dir>}"
src=""
for f in "$root"/slot*/run/saves/bench.sav.erosion; do
  [ -f "$f" ] || continue
  # A bake may still be writing it: skip sources whose mtime is under 120 s old.
  if [ -n "$(find "$f" -newermt '-120 seconds' 2>/dev/null)" ]; then continue; fi
  if [ -z "$src" ] || [ "$f" -nt "$src" ]; then src="$f"; fi
done
mkdir -p "$dest"
[ -n "$src" ] || { echo "warm_bake_cache: no bench.sav.erosion under $root"; exit 0; }
dst="$dest/bench.sav.erosion"
if [ -f "$dst" ] && [ ! "$src" -nt "$dst" ]; then
  echo "warm_bake_cache: $dst not older than $src: keeping"; exit 0
fi
tmp="$dst.tmp.$$"
trap 'rm -f "$tmp"' EXIT
cp -f "$src" "$tmp"
mv -f "$tmp" "$dst"
echo "warm_bake_cache: copied $src -> $dst"
