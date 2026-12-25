#!/usr/bin/env bash
set -u

# Print the scenario names whose stable hash bucket is D (0..4).
# The bucket depends only on the name itself, never on its position in
# the input, so inserting a name never moves other names between fifths.
# Usage: fifth_select.sh D   (scenario names, one per line, on stdin)
if [ "$#" -ne 1 ] || ! printf '%s' "$1" | grep -qE '^[0-4]$'; then
    printf 'usage: %s D (D in 0..4)\n' "${0##*/}" >&2
    exit 2
fi
d="$1"

while IFS= read -r name || [ -n "$name" ]; do
    # Skip blank lines: they name no scenario.
    [ -n "$name" ] || continue
    # cksum's first field is the hash; bucket is it modulo 5 fifths.
    hash="$(printf '%s' "$name" | cksum | awk '{print $1}')"
    if [ $((hash % 5)) -eq "$d" ]; then
        printf '%s\n' "$name"
    fi
done
