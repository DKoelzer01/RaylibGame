#!/usr/bin/env bash
set -u

# Print affected scenario names that still need to run in this fifth,
# in affected-list order. The caller runs under bash -e, so this script
# always exits 0, even for an empty affected list.
# Usage: fifth_additions.sh <selected-file> <s0-file> <whole-file> <affected-csv>
# The three files hold one scenario name per line; any may be empty or
# missing (treated as empty). Added names go to stdout, one per line;
# notes only go to stderr. No gh/network calls.

selected_file="${1:-}"
s0_file="${2:-}"
whole_file="${3:-}"
affected_csv="${4:-}"

# Membership test against a one-name-per-line file; a missing or empty
# file contains nothing.
in_file() {
    local file="$1" name="$2"
    [ -n "$file" ] && [ -f "$file" ] || return 1
    grep -Fxq -- "$name" "$file"
}

tags=""
eligible=0
printed=0

# Split the CSV on commas; empty entries name nothing.
# IFS splitting also handles a trailing comma with no extra entry.
old_ifs="$IFS"
IFS=','
# shellcheck disable=SC2206
entries=($affected_csv)
IFS="$old_ifs"

for entry in "${entries[@]}"; do
    # Trim surrounding spaces: they are not part of a name or tag.
    entry="${entry#"${entry%%[![:space:]]*}"}"
    entry="${entry%"${entry##*[![:space:]]}"}"
    [ -n "$entry" ] || continue

    if [ "$entry" = "ALL" ]; then
        printf 'ALL (not expanded in a fifth run)\n' >&2
        continue
    fi
    case "$entry" in
        tag:*)
            # Tags are never expanded; report them once, after the loop.
            if [ -n "$tags" ]; then tags="$tags, $entry"; else tags="$entry"; fi
            continue
            ;;
    esac

    # Already selected: silently skip, it is already in this fifth.
    if in_file "$selected_file" "$entry"; then continue; fi
    if in_file "$s0_file" "$entry"; then
        printf '%s (S0: runs in the s0 job)\n' "$entry" >&2
        continue
    fi
    if ! in_file "$whole_file" "$entry"; then
        printf '%s (not in the headless list)\n' "$entry" >&2
        continue
    fi

    eligible=$((eligible + 1))
    if [ "$printed" -lt 30 ]; then
        printf '%s\n' "$entry"
        printed=$((printed + 1))
    fi
done

if [ -n "$tags" ]; then
    printf 'affected tags, not run in this fifth: %s\n' "$tags" >&2
fi
if [ "$eligible" -gt 30 ]; then
    printf 'cap: added 30 of %s eligible affected names; %s left out by the cap\n' \
        "$eligible" "$((eligible - 30))" >&2
fi

exit 0
