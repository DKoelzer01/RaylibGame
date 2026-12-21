#!/usr/bin/env bash
# corpus_build.sh - build a corpus directory from a list of spec names.
#
# Usage: bash corpus_build.sh <spec-dir> <list-file> <corpus-dir>
#
# Reads nothing outside its three arguments.
# Exits: 0 on success (prints "OK <n> specs"), 1 on usage/argument errors,
# 2 if the corpus dir already exists, 3 for missing spec files, 4 for manifest
# verify failure (corpus dir is removed), 5 for a bad name, 6 for an empty list.
set -euo pipefail

script_dir="$(cd "$(dirname "$0")" && pwd)"

# digest() prints the sha256 of the file, first field only ("sha  path").
# Duplicated from manifest.sh on purpose: manifest.sh only verifies and has no
# generate mode, so a builder cannot reuse its digest and must compute it here.
digest() {
  if command -v sha256sum >/dev/null 2>&1; then
    sha256sum "$1" | awk '{print $1}'
  else
    shasum -a 256 "$1" | awk '{print $1}'
  fi
}

if [ "$#" -ne 3 ]; then
  echo "usage: bash corpus_build.sh <spec-dir> <list-file> <corpus-dir>" >&2
  exit 1
fi

spec_dir="$1"
list_file="$2"
corpus_dir="$3"

if [ ! -d "$spec_dir" ]; then
  echo "FAIL: spec-dir not a directory: $spec_dir" >&2
  exit 1
fi
if [ ! -f "$list_file" ]; then
  echo "FAIL: list-file not a regular file: $list_file" >&2
  exit 1
fi
if [ -e "$corpus_dir" ]; then
  echo "FAIL: corpus exists: $corpus_dir" >&2
  exit 2
fi

# Read the list file: strip one trailing CR (DOS lists), skip blank lines and
# trim whitespace around each name. Nothing is created yet - every collected
# name is validated below before any file is read, written or created.
names=()
while IFS= read -r name || [ -n "$name" ]; do
  name="${name%$'\r'}"
  name="${name#"${name%%[![:space:]]*}"}"
  name="${name%"${name##*[![:space:]]}"}"
  [ -z "$name" ] && continue
  names+=("$name")
done < "$list_file"

# Validate every collected name first; on any bad name nothing is created.
for name in ${names[@]+"${names[@]}"}; do
  if [ -z "$name" ]; then
    echo "FAIL bad name: $name" >&2
    exit 5
  fi
  if [[ "$name" == */* ]]; then
    echo "FAIL bad name: $name" >&2
    exit 5
  fi
  if [[ "$name" == .* ]]; then
    echo "FAIL bad name: $name" >&2
    exit 5
  fi
done

if [ "${#names[@]}" -eq 0 ]; then
  echo "FAIL: empty list: $list_file" >&2
  exit 6
fi

# Sort and dedupe so the corpus and the manifest are deterministic.
mapfile -t names < <(printf '%s\n' "${names[@]}" | sort -u)

# Every listed spec must exist before anything is created.
missing=()
for name in "${names[@]}"; do
  [ -f "$spec_dir/$name.md" ] || missing+=("$name")
done
if [ "${#missing[@]}" -gt 0 ]; then
  for name in $(printf '%s\n' "${missing[@]}" | sort); do
    echo "FAIL missing: $name" >&2
  done
  exit 3
fi

mkdir -p "$corpus_dir"
manifest="$corpus_dir/MANIFEST"
: > "$manifest"

for name in "${names[@]}"; do
  cp "$spec_dir/$name.md" "$corpus_dir/$name.md"
  sha="$(digest "$corpus_dir/$name.md")"
  # jq -nc, never printf, so names with quotes or backslashes stay valid JSON.
  jq -nc --arg id "$name" --arg pf "$name.md" --arg sha "$sha" \
    '{id:$id, class:"G", prompt_file:$pf, sha256:$sha}' >> "$manifest"
done

if ! bash "$script_dir/manifest.sh" "$manifest"; then
  echo "FAIL: manifest verify failed" >&2
  # Only this run created the corpus dir (it existed before -> exit 2 above).
  rm -rf "$corpus_dir"
  exit 4
fi

echo "OK ${#names[@]} specs"
