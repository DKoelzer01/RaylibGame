#!/bin/bash
# Saves a compact per-run summary of a self-hosted job (#1476) into ci-persist/summaries/<run id>/<job>/, outside the
# slot folders, so the deweyserver MCP tools (ci_summary, scenario_history) can read results without downloading logs.
#   save_summary.sh <job name>      (runs from the checkout; RUN, REF, GITHUB_RUN_ID, GITHUB_SHA come from the job)
# Keeps 30 days. Never fails the job.
set -u
job=${1:-job}
root="${RUNNER_WORKSPACE:-}/ci-persist/summaries"
[ -n "${RUNNER_WORKSPACE:-}" ] && [ -n "${GITHUB_RUN_ID:-}" ] || exit 0
dest="$root/$GITHUB_RUN_ID/$job"
mkdir -p "$dest" || exit 0
run="${RUN:-}"
# Only files written during this job count: newer than the slot file, which the job touches when it claims its slot. (#1786:
# a whole-minute age with 2 minutes' slack took another run's regression summary, written 39 s before this job began.)
# Without the slot file: the last 180 minutes.
fresh=(-mmin -180)
lock="${RUNNER_WORKSPACE}/ci-persist/slot${CI_SLOT:-}.lock"
[ -n "${CI_SLOT:-}" ] && [ -f "$lock" ] && fresh=(-newer "$lock")
{
    echo "{\"run\": $GITHUB_RUN_ID, \"attempt\": ${GITHUB_RUN_ATTEMPT:-1}, \"job\": \"$job\", \"branch\": \"${REF#refs/heads/}\","
    echo " \"sha\": \"${GITHUB_SHA:-}\", \"event\": \"${GITHUB_EVENT_NAME:-}\", \"saved\": \"$(date -u +%FT%TZ)\"}"
} > "$dest/meta.json"
cp tools/ci/known_failures.txt "$dest/" 2> /dev/null
if [ -n "$run" ] && [ -d "$run" ]; then
    # One line per scenario: name, verdict, wall, started, reason, host load (scenario_history and mergebot read columns by
    # position: only append) (the full results.json files stay in the job's artifact).
    : > "$dest/scenarios.tsv"
    while IFS= read -r f; do
        # (#2127) A list run's combined results.json (in the out folder, beside the per-scenario ones) holds every run; its
        # first "scenario" key duplicated the part's first scenario (audio/directions, determinism/state-hash).
        grep -q '^  "runs": \[' "$f" && continue
        # results.json is written by the game with one key per line: pull the few fields without jq
        name=$(grep -m1 '"scenario"' "$f" | sed 's/.*: *"\(.*\)",*/\1/')
        verdict=$(grep -m1 '"verdict"' "$f" | sed 's/.*: *"\(.*\)",*/\1/')
        reason=$(grep -m1 '"reason"' "$f" | sed 's/.*: *"\(.*\)",*/\1/' | tr '\t' ' ' | cut -c1-300)
        wall=$(grep -m1 '"wall_seconds"' "$f" | sed 's/.*: *\([0-9.]*\).*/\1/')
        started=$(grep -m1 '"started"' "$f" | sed 's/.*: *"\(.*\)",*/\1/')
        # (#2433) stamp.host_load; empty when null or missing
        load=$(grep -m1 '^  "stamp":' "$f" | sed -n 's/.*"host_load": *\([0-9][0-9.eE+-]*\).*/\1/p')
        printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$verdict" "$wall" "$started" "$reason" "$load" >> "$dest/scenarios.tsv"
    done < <(find "$run/scenarios" -name results.json "${fresh[@]}" 2> /dev/null)
    # Every FAIL line this job printed (scenario logs, the GPU check, the join and server tests' output in join.log (#2293), the regression). The slot's run
    # folder outlives jobs, so only files written during this job count ("${fresh[@]}", above).
    find "$run" -maxdepth 3 \( -name 'scenarios-*.log' -o -name 'terrain-gpu.log' -o -name 'join.log' -o -name 'regression-*.log' -o -path '*/join-logs/*.log' \) \
        "${fresh[@]}" -print0 2> /dev/null | xargs -0 -r cat | grep -E -- '-> FAIL|^=== ' | cut -c1-400 | sort -u > "$dest/fail_lines.txt"
    # (#4058) Parts the step timeout ended: one FAIL line each; the RUNNING scenarios they left behind fold into it
    # (a cascade was ~80 NEW lines: one per RUNNING results.json plus one per part). Their names go to $grouped.
    grouped="$dest/.grouped-names"; : > "$grouped"
    while IFS= read -r r; do
        read -r logName rc planned < "$r"
        [ "$rc" = started ] || continue
        part=${logName#scenarios-}; part=${part%.log}
        ran=$(find "$run/scenarios/part$part" "$run/scenarios/$part" -name results.json "${fresh[@]}" 2> /dev/null | grep -vc '/scenarios/[^/]*/results.json$')
        running=0
        while IFS= read -r rj; do
            grep -m1 '"scenario"' "$rj" | sed 's/.*: *"\(.*\)",*/\1/' >> "$grouped"
            running=$((running + 1))
        done < <(find "$run/scenarios/part$part" "$run/scenarios/$part" -name results.json "${fresh[@]}" 2> /dev/null | xargs -r grep -l '"verdict": "RUNNING"')
        detail=""
        [ -n "${planned:-}" ] && detail="ran $ran of $planned planned"
        if [ "$running" -gt 0 ]; then detail="${detail:+$detail; }$running left RUNNING - killed mid-run by the step timeout"; fi
        [ -n "${planned:-}" ] && detail="${detail:+$detail; }the rest never ran"
        echo "step: $logName -> FAIL: did not finish, its step's timeout ended it${detail:+ ($detail)}"
    done < <(find "$run" -maxdepth 1 -name 'rc-*.txt' "${fresh[@]}" 2> /dev/null | sort) >> "$dest/fail_lines.txt"
    # (#2293, #4058) A RUNNING scenario of a part that finished normally is a real hang, one FAIL line each; the ones
    # a timed-out part accounts for are skipped. Match the name file by FILENAME, not NR == FNR: with an empty
    # $grouped, NR == FNR is true for every record of scenarios.tsv and swallows the whole file.
    awk -F'\t' -v gf="$grouped" 'FILENAME == gf { g[$0] = 1; next } $2 == "RUNNING" && !($1 in g) {
        print "scenario: " $1 " -> FAIL: still RUNNING when the job ended (hung: its step timed out or was cancelled)" }' \
        "$grouped" "$dest/scenarios.tsv" 2> /dev/null | sort -u >> "$dest/fail_lines.txt"
    rm -f "$grouped"
    find "$run" -maxdepth 1 -name 'regression-summary-*.md' "${fresh[@]}" -exec cp {} "$dest/" \; 2> /dev/null
fi
# Retention: 30 days
find "$root" -mindepth 1 -maxdepth 1 -type d -mtime +30 -exec rm -rf {} + 2> /dev/null
echo "summary saved: $dest ($(wc -l < "$dest/scenarios.tsv" 2> /dev/null || echo 0) scenarios)"
exit 0
