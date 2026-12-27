#!/usr/bin/env bash
set -eu

if [ "$#" -ne 3 ]; then
  echo "usage: $0 <model.rbm> <licence-source-dir> <pack-dir>" >&2
  exit 1
fi

model="$1"
licence_dir="$2"
pack_dir="$3"

# Validate all inputs before creating anything.
if [ ! -f "$model" ]; then
  echo "error: model is not a regular file: $model" >&2
  exit 1
fi

base="$(basename "$model")"
case "$base" in
  *.rbm) ;;
  *)
    echo "error: model basename must end .rbm: $base" >&2
    exit 1
    ;;
esac

if [ ! -d "$licence_dir" ]; then
  echo "error: licence dir is not a directory: $licence_dir" >&2
  exit 1
fi

for f in LICENSE NOTICE PROVENANCE.txt; do
  if [ ! -f "$licence_dir/$f" ]; then
    echo "error: licence file is not a regular file: $licence_dir/$f" >&2
    exit 1
  fi
done

if [ -e "$pack_dir" ] || [ -L "$pack_dir" ]; then
  echo "error: pack dir already exists: $pack_dir" >&2
  exit 1
fi

mkdir -p "$pack_dir"
# Remove the incomplete pack on any failure so a retry starts clean.
trap 'rm -rf "$pack_dir"' ERR
# Also handle failures that exit without ERR (e.g. trap on EXIT would run on success too,
# so use ERR only and clear it below).

cp "$model" "$pack_dir/$base"
for f in LICENSE NOTICE PROVENANCE.txt; do
  cp "$licence_dir/$f" "$pack_dir/$f"
done

hash="$(sha256sum "$pack_dir/$base" | awk '{print $1}')"
printf 'base %s %s\n' "$base" "$hash" > "$pack_dir/manifest.txt"

trap - ERR
exit 0
