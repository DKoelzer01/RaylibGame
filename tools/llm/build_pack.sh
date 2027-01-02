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
case "$base" in *[[:space:]]*|*\\*) echo "error: model basename must not contain whitespace or backslash: $base" >&2; exit 1 ;; esac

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

pack_created=0
cleanup() { if [ "$pack_created" -eq 1 ]; then rm -rf -- "$pack_dir"; fi; }
trap cleanup ERR
trap 'cleanup; exit 130' INT
trap 'cleanup; exit 143' TERM
trap 'cleanup; exit 129' HUP
mkdir -p -- "$(dirname -- "$pack_dir")"
mkdir -- "$pack_dir"
pack_created=1

cp "$model" "$pack_dir/$base"
for f in LICENSE NOTICE PROVENANCE.txt; do
  cp "$licence_dir/$f" "$pack_dir/$f"
done

hash="$(sha256sum < "$pack_dir/$base" | awk '{print $1}')"
if ! printf '%s' "$hash" | grep -Eq '^[0-9a-f]{64}$'; then echo "error: failed to hash model: $pack_dir/$base" >&2; cleanup; exit 1; fi
printf 'base %s %s\n' "$base" "$hash" > "$pack_dir/manifest.txt"
for f in LICENSE NOTICE PROVENANCE.txt; do
  hash="$(sha256sum < "$pack_dir/$f" | awk '{print $1}')"
  if ! printf '%s' "$hash" | grep -Eq '^[0-9a-f]{64}$'; then echo "error: failed to hash licence file: $pack_dir/$f" >&2; cleanup; exit 1; fi
  printf 'file %s %s\n' "$f" "$hash" >> "$pack_dir/manifest.txt"
done

trap - ERR INT TERM HUP
exit 0
