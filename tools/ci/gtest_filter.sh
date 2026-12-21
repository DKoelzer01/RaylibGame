#!/bin/bash
# (#5092) Prints the gtest filter for the hosted unit-test step from tools/ci/known_gtest_failures.txt:
#   tools/ci/gtest_filter.sh [LIST]            blocking filter: "*-A:B" (every test but the listed ones), "*" for an empty list
#   tools/ci/gtest_filter.sh --only [LIST]     report filter: "A:B" (only the listed tests), empty output for an empty list
# A line is "Suite.Test | #issue | [owner, until date] reason"; comment (#) and blank lines are skipped. Pure: prints only.
only=0
if [ "${1:-}" = --only ]; then only=1; shift; fi
list="${1:-$(dirname "$0")/known_gtest_failures.txt}"
names=$(tr -d '\r' < "$list" | awk -F'|' '
    /^[[:space:]]*(#|$)/ { next }
    { n = $1; gsub(/^[[:space:]]+|[[:space:]]+$/, "", n); if (n != "") printf "%s%s", (c++ ? ":" : ""), n }')
if [ "$only" = 1 ]; then printf '%s\n' "$names"
elif [ -z "$names" ]; then echo '*'
else echo "*-$names"; fi
