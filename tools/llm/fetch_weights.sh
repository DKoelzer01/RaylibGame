#!/usr/bin/env bash
# Developer tool only: fetches model weights for local development.
# Players do not run this; there is no fetch step for players.
set -u

usage() {
  echo "Usage: $0 [--check] [--base-url URL] MANIFEST TARGET" >&2
  exit 1
}

sha() {
  if command -v sha256sum >/dev/null 2>&1; then
    sha256sum "$1" | awk '{print $1}'
  else
    shasum -a 256 "$1" | awk '{print $1}'
  fi
}

check=0
BASE="${RAYLIBGAME_WEIGHTS_URL:-}"

while [ $# -gt 0 ]; do
  case "$1" in
    --check)
      check=1
      shift
      ;;
    --base-url)
      shift
      BASE="$1"
      shift
      ;;
    *)
      break
      ;;
  esac
done

if [ $# -ne 2 ]; then
  usage
fi

MANIFEST="$1"
TARGET="$2"

if [ -z "$BASE" ]; then
  if [ "$check" -eq 0 ]; then
    echo "fetch_weights: no base url" >&2
    exit 1
  fi
fi

while IFS= read -r line || [ -n "$line" ]; do
  line="${line%$'\r'}"

  case "$line" in
    \#*|"") continue ;;
  esac

  read -r kind path hash rest <<< "$line"

  if [ "$kind" = "schema" ]; then
    if [ -n "$path" ] && [ -n "$hash" ] && [ -z "$rest" ] && printf '%s' "$hash" | grep -qE '^[0-9a-fA-F]{64}$'; then
      continue
    fi
    echo "fetch_weights: bad manifest line: $line" >&2
    exit 1
  fi

  if { [ "$kind" != "file" ] && [ "$kind" != "adapter" ] && [ "$kind" != "base" ]; } || [ -z "$path" ] || [ -z "$hash" ] || [ -n "$rest" ]; then
    echo "fetch_weights: bad manifest line: $line" >&2
    exit 1
  fi

  if ! printf '%s' "$hash" | grep -qE '^[0-9a-fA-F]{64}$'; then
    echo "fetch_weights: bad manifest line: $line" >&2
    exit 1
  fi

  dest="$TARGET/$path"

  if [ -f "$dest" ]; then
    current_hash="$(sha "$dest")"
    if [ "$current_hash" = "$hash" ]; then
      continue
    fi
  fi

  if [ "$check" -eq 1 ]; then
    if [ ! -f "$dest" ]; then
      echo "fetch_weights: missing: $path" >&2
      exit 1
    else
      echo "fetch_weights: hash mismatch: $path" >&2
      exit 1
    fi
  fi

  mkdir -p "$(dirname "$dest")"

  if ! curl -fsSL --retry 3 -o "$dest.part" "$BASE/$path"; then
    rm -f "$dest.part"
    exit 1
  fi

  part_hash="$(sha "$dest.part")"
  if [ "$part_hash" != "$hash" ]; then
    rm -f "$dest.part"
    echo "fetch_weights: hash mismatch: $path" >&2
    exit 1
  fi

  mv "$dest.part" "$dest"

done < "$MANIFEST"

exit 0
