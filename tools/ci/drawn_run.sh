#!/bin/bash
# (#3902) Draws the night's share (tools/ci/drawn_share.sh; names on stdin, one a line) in chunks, in the current folder.
# The share rarely fits the step, so the order is rotated by week (another part of the list goes first each time), no new
# chunk starts after DRAWN_STOP_S, DRAWN_LIMIT_S ends the running ones, and the names not drawn are listed.
#
#   tools/ci/drawn_run.sh WEEK PARTS -- game command...   (--scenario and --scenario-out are appended)
#
# Writes scenarios-drawn-C.log and rc-drawnC.txt per chunk for tools/ci/mark_failures.sh. Exit 1 only for a failed or
# broken chunk, or when nothing was drawn (rc-drawn0.txt); the time limit alone is not a failure.
set -u
week=${1:?usage: drawn_run.sh WEEK PARTS -- cmd...}; parts=${2:?}; shift 2
[ "${1:-}" = "--" ] && shift
stop=${DRAWN_STOP_S:-1140}; limit=${DRAWN_LIMIT_S:-1320}; size=${DRAWN_CHUNK:-4}
here=$(cd "$(dirname "$0")" && pwd)
sum=${GITHUB_STEP_SUMMARY:-/dev/null}
mapfile -t names
n=${#names[@]}
order=()
# 618/1000 of the list further each week (the golden ratio): the starts stay spread over the list whatever its length
if [ "$n" -gt 0 ]; then
    start=$((week * 618 % 1000 * n / 1000))
    order=("${names[@]:start}" "${names[@]:0:start}")
fi
echo "drawn share, week $week: $n scenarios: ${order[*]:-none}" | tee -a "$sum"
claims=$(mktemp -d)
worker() {
    local c sel plan rc bad=0
    for ((c = 1; (c - 1) * size < n; c++)); do
        [ $SECONDS -lt "$stop" ] || break
        mkdir "$claims/$c" 2> /dev/null || continue # another worker's
        plan=("${order[@]:(c - 1) * size:size}")
        sel=$(IFS=,; echo "${plan[*]}")
        echo "scenarios-drawn-$c.log started ${#plan[@]}" > rc-drawn$c.txt
        # "tag:none" (no scenario has it) makes a chunk of one name a list run too, with its "=== NAME FAIL" line
        bash "$here/step_timeout.sh" $((limit - SECONDS)) -- "$@" --scenario "tag:none,$sel" --scenario-no-record \
            --scenario-out "$PWD/scenarios/drawn-$c" > scenarios-drawn-$c.log 2>&1
        rc=$?
        if [ $rc -eq 124 ]; then
            # ended by the limit: the scenario it was in is undrawn, not hung (mark_failures counts a RUNNING results.json)
            grep -rlF '"verdict": "RUNNING"' "scenarios/drawn-$c" 2> /dev/null |
                while IFS= read -r f; do mv "$f" "${f%.json}.cut.json"; done
            rc=0
        fi
        echo "scenarios-drawn-$c.log $rc ${#plan[@]}" > rc-drawn$c.txt
        [ $rc -eq 0 ] || bad=1
        grep -E "^scenario: " scenarios-drawn-$c.log | grep -vE "heartbeat|waiting" || true
    done
    return $bad
}
SECONDS=0
pids=()
for ((w = 0; w < parts; w++)); do worker "$@" & pids+=($!); done
bad=0
for p in "${pids[@]}"; do wait "$p" || bad=1; done
rm -rf "$claims"
drawn=$(cat scenarios-drawn-*.log 2> /dev/null | sed -nE 's/^scenario: === ([^ ]+) (PASS|FAIL|SKIP) in .*/\1/p')
undrawn=()
for s in "${order[@]}"; do grep -qxF -- "$s" <<< "$drawn" || undrawn+=("$s"); done
echo "drawn share: $((n - ${#undrawn[@]})) of $n drawn" | tee -a "$sum"
if [ ${#undrawn[@]} -gt 0 ]; then
    echo "drawn share, NOT drawn (${#undrawn[@]}): ${undrawn[*]}" | tee -a "$sum"
    echo "::warning::drawn share: ${#undrawn[@]} of $n scenarios not drawn"
fi
if [ $((n - ${#undrawn[@]})) -eq 0 ]; then
    echo "drawn share: no progress" > scenarios-drawn-0.log
    echo "scenarios-drawn-0.log 1 $n" > rc-drawn0.txt
    echo "::error::drawn share: no scenario was drawn"
    bad=1
fi
exit $bad
