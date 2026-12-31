#!/bin/bash
# (#5649) Static check 23: the Linux job's "Configure" and "Build game + game_tests" commands in pr-checks.yml match
# ccache-warm.yml's. PR builds restore the cache that ccache-warm.yml saves: with other flags, paths or targets they miss.
#
#   tools/ci/ccache_drift_check.sh [PR_CHECKS_YML CCACHE_WARM_YML]   run from the repo root; the paths default to the workflows
#
# Compares each step's `run:` block in job `linux`, leaving out blank lines, comments and the job-summary line (`{ echo "###
# ...`, its title differs). Exit 1 on a difference, or when a block is not found.
set -uo pipefail
export LC_ALL=C
PR="${1:-.github/workflows/pr-checks.yml}"
WARM="${2:-.github/workflows/ccache-warm.yml}"

# run_block <file> <step name>: the lines of that step's `run: |` block in job `linux`, indentation removed
run_block() {
    tr -d '\r' < "$1" | awk -v want="- name: $2" '
        /^  [A-Za-z0-9_-]+:[ \t]*$/ { job = ($1 == "linux:"); step = 0; run = 0; next }
        !job { next }
        { t = $0; sub(/^[ \t]+/, "", t); ind = length($0) - length(t) }
        run && t != "" && ind <= runind { run = 0 }
        run { if (t != "" && t !~ /^#/ && t !~ /^\{ echo "###/) print t; next }
        t ~ /^- / { step = (t == want); next }
        step && t ~ /^run:[ \t]*\|/ { run = 1; runind = ind }'
}

errors=0
for name in "Configure" "Build game + game_tests"; do
    a="$(run_block "$PR" "$name")"
    b="$(run_block "$WARM" "$name")"
    if [ -z "$a" ] || [ -z "$b" ]; then
        f="$PR"; [ -n "$a" ] && f="$WARM"
        echo "::error file=$f::static check 23: no \"run: |\" block for step \"$name\" in job linux (renamed? update tools/ci/ccache_drift_check.sh)"
        errors=$((errors + 1))
    elif [ "$a" != "$b" ]; then
        echo "::error file=$WARM::static check 23: the Linux \"$name\" commands differ from $PR: keep them the same, or PR builds miss the warmed ccache"
        diff <(printf '%s\n' "$a") <(printf '%s\n' "$b") | sed 's/^/    /'
        errors=$((errors + 1))
    fi
done
echo "ccache_drift: $errors difference(s)"
[ "$errors" -eq 0 ]
