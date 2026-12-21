#!/usr/bin/env bash
# manifest.sh - verify every prompt file in a probe manifest carries its recorded sha256.
# Usage: bash manifest.sh <manifest.jsonl>
set -euo pipefail

# --- helpers ---

digest() {
  # sha256 of the file, first field only (sha256sum and shasum agree on layout).
  local file="$1"
  if command -v sha256sum >/dev/null 2>&1; then
    sha256sum "$file" | awk '{print $1}'
  else
    shasum -a 256 "$file" | awk '{print $1}'
  fi
}

# --- argument check ---

if [ "$#" -ne 1 ]; then
  echo "usage: bash manifest.sh <manifest.jsonl>" >&2
  exit 1
fi

manifest="$1"

if [ ! -f "$manifest" ]; then
  echo "FAIL: no such manifest: $manifest"
  exit 1
fi

if ! command -v jq >/dev/null 2>&1; then
  echo "FAIL: jq is required"
  exit 1
fi

# --- directory of the manifest (prompt_file is relative to it) ---

dir="$(cd "$(dirname "$manifest")" && pwd)"

# --- per-line validation and digest check ---

probes=0
n=0

while IFS= read -r line || [ -n "$line" ]; do
  # Strip one trailing CR (CRLF-safe).
  line="${line%$'\r'}"

  # Whitespace-only lines are skipped but still numbered.
  if [[ -z "${line//[[:space:]]/}" ]]; then
    n=$((n + 1))
    continue
  fi

  n=$((n + 1))

  # One jq call: type check on all four fields and class membership.
  # jq error or empty output = BAD.
  result=$(printf '%s' "$line" | jq -re '
    (.id     | type == "string") and
    (.class  | type == "string" and (. == "G" or . == "T" or . == "Q")) and
    (.prompt_file | type == "string") and
    (.sha256 | type == "string" and test("^[0-9a-fA-F]{64}$"))
  ' 2>/dev/null) || result=""

  if [ "$result" != "true" ]; then
    echo "FAIL line $n: invalid JSON or bad field"
    exit 1
  fi

  # Extract fields with separate jq -r calls.
  id=$(printf '%s' "$line" | jq -r '.id')
  prompt_file=$(printf '%s' "$line" | jq -r '.prompt_file')
  sha256_expected=$(printf '%s' "$line" | jq -r '.sha256')

  # Resolve prompt file path relative to the manifest's directory.
  prompt_path="$dir/$prompt_file"

  if [ ! -f "$prompt_path" ]; then
    echo "FAIL $id: no such prompt file: $prompt_file"
    exit 1
  fi

  # Compute digest.
  got=$(digest "$prompt_path")

  if [ -z "$got" ]; then
    echo "FAIL $id: sha256sum failed"
    exit 1
  fi

  # Case-insensitive comparison.
  got_lower=$(printf '%s' "$got" | tr 'A-F' 'a-f')
  want_lower=$(printf '%s' "$sha256_expected" | tr 'A-F' 'a-f')

  if [ "$got_lower" != "$want_lower" ]; then
    echo "FAIL $id: digest mismatch: expected $sha256_expected, got $got"
    exit 1
  fi

  probes=$((probes + 1))
done < "$manifest"

echo "OK $probes probes"
exit 0
