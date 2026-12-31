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
        if [[ "${planned:-}" =~ ^[0-9]+$ ]] && [ $((planned - ran)) -gt 0 ]; then detail="${detail:+$detail; }ran out of time, $((planned - ran)) not run"; fi
        echo "step: $logName -> FAIL: did not finish, its step's timeout ended it${detail:+ ($detail)}"
    done < <(find "$run" -maxdepth 1 -name 'rc-*.txt' "${fresh[@]}" 2> /dev/null | sort) >> "$dest/fail_lines.txt"
    # (#2293, #4058) A RUNNING scenario of a part that finished normally is a real hang, one FAIL line each; the ones
    # a timed-out part accounts for are skipped. Match the name file by FILENAME, not NR == FNR: with an empty
    # $grouped, NR == FNR is true for every record of scenarios.tsv and swallows the whole file.
    awk -F'\t' -v gf="$grouped" 'FILENAME == gf { g[$0] = 1; next } $2 == "RUNNING" && !($1 in g) {
        print "scenario: " $1 " -> FAIL: still RUNNING when the job ended (hung: its step timed out or was cancelled)" }' \
        "$grouped" "$dest/scenarios.tsv" 2> /dev/null | sort -u >> "$dest/fail_lines.txt"
    rm -f "$grouped"
    # (#6430) A TIMEOUT verdict prints `-> TIMEOUT`, not `-> FAIL`, so the log grep above misses it: one FAIL line
    # each from scenarios.tsv, unless the log already printed `-> FAIL` for that name.
    failed="$dest/.failed-names"; : > "$failed"
    grep -E '^scenario: [^ ]+ -> FAIL' "$dest/fail_lines.txt" 2> /dev/null | sed 's/^scenario: \([^ ]*\) -> FAIL.*/\1/' | sort -u > "$failed"
    awk -F'\t' -v ff="$failed" 'FILENAME == ff { f[$0] = 1; next } $2 == "TIMEOUT" && !($1 in f) {
        line = "scenario: " $1 " -> FAIL: timed out (verdict TIMEOUT)"; if ($5 != "") line = line ": " $5; print line }' \
        "$failed" "$dest/scenarios.tsv" 2> /dev/null | sort -u >> "$dest/fail_lines.txt"
    rm -f "$failed"
    # (#5791) What ran, in words, into the job summary: a scenario step the limit ended says how far it got, and the
    # headless list says which share of it ran and passed (a scheduled run takes a fifth, #5455; green alone hides that).
    say() { echo "$1"; [ -z "${GITHUB_STEP_SUMMARY:-}" ] || printf '\n%s\n' "$1" >> "$GITHUB_STEP_SUMMARY"; }
    pct() { [ "$2" -gt 0 ] && echo " ($(($1 * 100 / $2))%)"; }
    ended="a step or job time limit, or a cancel, ended it"
    hparts=0 hran=0 hpassed=0 hplanned=0 hstopped=0
    while IFS= read -r r; do
        read -r logName rc planned < "$r"
        case "$logName" in scenarios-extra.log) continue ;; scenarios-*.log) ;; *) continue ;; esac
        part=${logName#scenarios-}; part=${part%.log}
        # ran: a verdict other than RUNNING or SKIP
        read -r ran passed < <(find "$run/scenarios/part$part" "$run/scenarios/$part" -name results.json "${fresh[@]}" 2> /dev/null |
            while IFS= read -r rj; do grep -q '^  "runs": \[' "$rj" || grep -m1 '"verdict"' "$rj"; done |
            awk '/"PASS"/ { p++ } !/"(RUNNING|SKIP)"/ { n++ } END { print n + 0, p + 0 }')
        if [[ "$part" =~ ^[0-9]+$ ]]; then
            hparts=$((hparts + 1)); hran=$((hran + ran)); hpassed=$((hpassed + passed)); hplanned=$((hplanned + ${planned:-0}))
            [ "$rc" != started ] || hstopped=1
        elif [ "$rc" = started ]; then
            extra=""
            if [[ "${planned:-}" =~ ^[0-9]+$ ]] && [ $((planned - ran)) -gt 0 ]; then extra=", ran out of time, $((planned - ran)) not run"; fi
            say "**$part scenarios: stopped at the limit, $ran of ${planned:-?} ran** ($passed passed; $ended$extra)."
        else
            say "$part scenarios: $ran${planned:+ of $planned} ran, $passed passed."
        fi
    done < <(find "$run" -maxdepth 1 -name 'rc-*.txt' "${fresh[@]}" 2> /dev/null | sort)
    if [ "$hparts" -gt 0 ]; then
        if [ "$hstopped" != 0 ] && [ "$hplanned" -gt "$hran" ]; then
            say "**headless scenarios: stopped at the limit, $hran of $hplanned ran** ($hpassed passed; $ended, ran out of time, $((hplanned - hran)) not run)."
        elif [ "$hstopped" != 0 ]; then
            say "**headless scenarios: stopped at the limit, $hran of $hplanned ran** ($hpassed passed; $ended)."
        fi
        total=$hplanned note=""
        if [ "${GITHUB_EVENT_NAME:-}" = schedule ]; then
            total="" fifth=""
            share=$(find "$run" -maxdepth 1 -name scenario-share.txt "${fresh[@]}" 2> /dev/null)
            [ -z "$share" ] || read -r total fifth < "$share"
            [ -z "$total" ] || note=" This scheduled run takes fifth $fifth of 5 ($hplanned scenarios): the other $((total - hplanned)) were not part of it."
        fi
        if [ -n "$total" ]; then
            say "**headless scenarios: $hpassed of the $total selected passed$(pct "$hpassed" "$total"), $hran ran$(pct "$hran" "$total").** Skip-listed and filtered scenarios are not counted.$note"
        else
            say "**headless scenarios: $hpassed passed, $hran ran.** A scheduled run takes a fifth of the list; its size was not recorded."
        fi
    fi
    find "$run" -maxdepth 1 -name 'regression-summary-*.md' "${fresh[@]}" -exec cp {} "$dest/" \; 2> /dev/null
fi
# Retention: 30 days
find "$root" -mindepth 1 -maxdepth 1 -type d -mtime +30 -exec rm -rf {} + 2> /dev/null
echo "summary saved: $dest ($(wc -l < "$dest/scenarios.tsv" 2> /dev/null || echo 0) scenarios)"
exit 0
