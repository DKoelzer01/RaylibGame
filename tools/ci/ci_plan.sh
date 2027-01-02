#!/bin/bash
# (#1871) What a self-hosted run does: its tier, and for a PR's run the scenarios its changes need. Writes to $GITHUB_OUTPUT
# (or prints): tier=affected|batch|full, skip=true|false, scenarios=<--scenario list, "ALL", or "">, server=true|false,
# regression=true|false, run_date=<UTC date the plan job ran>, and says why in the job summary.
#
#   affected  a dispatch on a PR's branch (its runner evidence): the build, the unit tests, the GPU check when its paths
#             changed (tools/ci/gpu_changes.sh), and only the scenarios tools/ci/scenario_map.txt maps its changes to
#             (diffed against the merge base with the integration branch or ladder, whichever is nearer).
#   batch     the integration branch every few hours (the schedule), or a dispatch on it: one fifth of the headless
#             scenarios (fifth_select.sh) plus the affected set, the server and join tests, the nightly-only steps.
#             Skipped when its commit already has a passing run (#2219).
#   full      the nightly, a push to develop, or a dispatch with tier=full (before staging -> develop and develop -> main):
#             the batch plus the headless regression (the weekly, or when asked).
#
# Env: EVENT, SCHEDULE (github.event.schedule), REF, TIER_INPUT (auto|affected|batch|full), REGRESSION_INPUT (none|headless),
# INTEGRATION (the integration branch: vars.INTEGRATION_BRANCH, default staging),
# GH_TOKEN and GITHUB_REPOSITORY (the skip markers: commit statuses, #2144), HEAD_SHA (tests: another commit than HEAD).
# --dry: accepted for old callers; the plan posts nothing (the `passed` job posts the marker, #2219).
set -u
: "${1:-}" # --dry (nothing to leave out any more)
out="${GITHUB_OUTPUT:-/dev/stdout}"
summary="${GITHUB_STEP_SUMMARY:-/dev/null}"
integration="${INTEGRATION:-staging}"
branch="${REF#refs/heads/}"
nightlyCron="0 5 * * *"
weeklyCron="0 5 * * 4" # (#3902) the weekly run: Thursday 05:00 UTC, the nightly plus the slow jobs
tier="" skip=false regression=false why="" kind="" fifth="" batch_affected=""
case "${EVENT:-workflow_dispatch}" in
    schedule)
        # (user, 2026-11-28) the nightly always runs, so a release candidate is tested even on a quiet day
        # (#3902) the weekly run adds the regression shards; the nightly no longer runs them
        if [ "${SCHEDULE:-}" = "$weeklyCron" ]; then tier=full; regression=true; why="the weekly run"
        elif [ "${SCHEDULE:-}" = "$nightlyCron" ]; then
            tier=full; why="the nightly"
            # On Thursdays (UTC) both crons fire at once on the same runners: the weekly run does all the nightly does.
            if [ "$(date -u +%u)" = 4 ]; then skip=true; why="the nightly on a Thursday (UTC): the weekly run covers it"; fi
        else tier=batch; kind=batch; fi ;;
    push)
        tier=full; why="a push to $branch" ;;
    *)
        tier="${TIER_INPUT:-auto}"
        # scheduled: a batch started from outside (a cron on deweyserver until this file's schedule is on main, which is the
        # only copy GitHub's schedules read): the same skip as the schedule's
        if [ "$tier" = scheduled ]; then tier=batch; kind=batch
        elif [ "$tier" = auto ] || [ -z "$tier" ]; then
            case "$branch" in "$integration"|develop|main) tier=batch; why="a dispatch on $branch" ;; *) tier=affected; why="a dispatch on $branch (a PR's evidence)" ;; esac
        else why="a dispatch asking for tier $tier"; fi ;;
esac
# (#2219, user 2026-11-28) The skip marker is the commit status "self-hosted/passed", which selfhosted.yml's `passed` job
# posts on a commit when a batch or full run of it passed (known failures allowed). Every runner and the hosted Plan job
# see the same one. A run that failed, was cancelled or is still going covers nothing, so the next batch runs it again.
repo="${GITHUB_REPOSITORY:-DKoelzer01/RaylibGame}"
head=$(git rev-parse "${HEAD_SHA:-HEAD}" 2>/dev/null || echo "")
ctx="self-hosted/passed"
marked() { # does commit $1 carry the status? (exit 2: the API can't be read)
    local n; n=$(gh api "repos/$repo/commits/$1/statuses?per_page=100" --jq "[.[] | select(.context == \"$ctx\")] | length" 2>/dev/null) || return 2
    [ "${n:-0}" -gt 0 ]
}
if [ -n "$kind" ]; then # the timed batch: skipped when its commit already has a passing batch or full run
    marked "$head"; rc=$?
    if [ -n "$head" ] && [ $rc = 0 ]; then
        skip=true; why="$branch at ${head:0:8} already has a passing batch or full run"
    else
        # the newest first-parent ancestor with a passing run (20 at most: one API call each)
        last="" covered=""
        if [ $rc = 1 ]; then
            for c in $(git rev-list --first-parent -n 20 "$head^" 2>/dev/null); do
                if marked "$c"; then last=${c:0:8}; covered=$(git rev-list --count "$c..$head"); break; fi
            done
        fi
        why="the $kind run of $branch at ${head:0:8}$([ -n "$last" ] && echo ", covering $last..${head:0:8}: $covered commits")"
        [ $rc = 2 ] && why="$why (the commit statuses can't be read: not skipped)"
    fi
fi
[ "${REGRESSION_INPUT:-none}" = headless ] && regression=true
# (#2706) A PR's run on a commit that already has a finished run (success or failure, not cancelled) repeats that run's
# verdict at once instead of rebuilding and rerunning it: 36 of 37 runs on 11-29/30 were hand dispatches, several on
# the same commit. Its plan fails when the earlier run failed, so the merge bot (it reads the newest run on the head SHA)
# never sees a pass that wasn't earned. FORCE=true (the dispatch's force input) runs it again.
dup=""
if [ "$tier" = affected ] && [ "${FORCE:-false}" != true ] && [ -n "$head" ]; then
    dup=$(gh api "repos/$repo/actions/workflows/selfhosted.yml/runs?head_sha=$head&status=completed&per_page=30" \
        --jq "[.workflow_runs[] | select(.id != ${GITHUB_RUN_ID:-0} and (.conclusion == \"success\" or .conclusion == \"failure\"))] | sort_by(.created_at) | last | select(. != null) | \"\(.id) \(.conclusion)\"" 2>/dev/null) || dup=""
    if [ -n "$dup" ]; then
        skip=true; why="$why; ${head:0:8} already has run ${dup% *} (${dup#* }): its verdict stands (dispatch with force=true to run it again)"
    fi
fi

map_files_to_scenarios() { # globals in: files, baseSha; out: scenarios, server
    local map; map="$(dirname "$0")/scenario_map.txt"
    local -A want=()
    local all=0 unmatched=0
    add() { local t; IFS=',' read -ra ts <<< "$1"; for t in "${ts[@]}"; do t="${t// /}"; [ -z "$t" ] && continue
            case "$t" in
                ALL) all=1 ;; SERVER) server=true ;;
                MAIN) # (#2361) main.cpp: everything when a changed line touches the argv loop, the window and config startup
                      # or the scenario harness hooks, else the join and frame paths its sections serve
                      if git diff -U0 "$baseSha" "${HEAD_SHA:-HEAD}" -- src/space/main.cpp 2>/dev/null | grep -E '^[+-][^+-]' |
                              grep -Eq 'argv|argc|InitWindow|SetConfigFlags|SetTargetFPS|Scenario[A-Za-z_]*\(|gameState *=[^=]'; then
                          all=1; why="$why; main.cpp touches argv or startup"
                      else server=true; want["tag:world"]=1; want["tag:frames"]=1; fi ;;
                *) want["$t"]=1 ;;
            esac; done; }
    local mapText; mapText=$(tr -d '\015' < "$map") # a Windows checkout has CRLF
    # (#2859) the nightly list's timing lines (its names minus the quarantined ones)
    local nightlySlow; nightlySlow=$(tr -d '\015' < "$(dirname "$0")/nightly_scenarios.txt" | sed -e '/^[[:space:]]*#/d' -e 's/#.*//' -e 's/[[:space:]]//g' -e '/^$/d' |
                  grep -vxFf <(bash "$(dirname "$0")/quarantine_list.sh" --names) 2> /dev/null || true)
    local default; default=$(grep -E '^DEFAULT \| ' <<< "$mapText" | head -1); default="${default##* | }"
    local f hit line re tg n
    while read -r f; do
        [ -z "$f" ] && continue
        hit=0
        # the scenarios in a changed scenario file, unless they are local-only (static check 5's list: they need the PC)
        if [[ "$f" == tests/scenarios/*.cpp ]] && [ -f "$f" ] && ! grep -o 's.tags = {[^}]*}' "$f" | grep -qE '"(perf|visual|fx|light|local)"'; then
            for n in $(grep -o 'SCENARIO("[^"]*")' "$f" | sed 's/SCENARIO("\(.*\)")/\1/'); do
                # (#2859) A slow nightly-listed scenario (world/surface-views, ~1,400 s) is not run by name for a change to its
                # file: it timed out the step and reddened every PR touching it. The full tier still runs it; a scenario_map.txt
                # line that names it does too. A quarantined one stays: its fix PR needs the evidence.
                if grep -qxF "$n" <<< "$nightlySlow"; then why="$why; $n is nightly-only"; hit=1; continue; fi
                add "$n"; hit=1
            done
        fi
        while IFS= read -r line; do
            case "$line" in ""|"#"*|"DEFAULT | "*) continue ;; esac
            re="${line% | *}" tg="${line##* | }"
            printf '%s\n' "$f" | grep -Eq "$re" && { add "$tg"; hit=1; }
        done <<< "$mapText"
        [ $hit = 0 ] && case "$f" in src/*|resources/*) unmatched=1 ;; esac
    done <<< "$files"
    [ $unmatched = 1 ] && add "$default"
    # A mapped name this branch doesn't have (the map serves staging and ladder) is dropped: the game exits 2 when a
    # --scenario list matches nothing, and a list with one unknown name among others would hide it.
    for n in "${!want[@]}"; do
        case "$n" in tag:*) continue ;; esac
        grep -rqF "SCENARIO(\"$n\"" tests/scenarios 2>/dev/null || { unset "want[$n]"; why="$why; $n is not on this branch"; }
    done
    if [ $all = 1 ]; then server=true
        if [ "$tier" = batch ] && [ ${#want[@]} -gt 0 ]; then scenarios="ALL,$(printf '%s\n' "${!want[@]}" | sort | paste -sd, -)"
        else scenarios=ALL; fi
    else scenarios=$(printf '%s\n' "${!want[@]}" | sort | paste -sd, -); fi
}
scenarios="" server=false
if [ "$tier" = affected ]; then
    # The changed paths against the nearer base (the integration branch or ladder: a PR targets one of them).
    files="" base=""
    for b in "$integration" ladder; do
        git fetch --quiet --depth=300 origin "$b" 2>/dev/null || continue
        mb=$(git merge-base "${HEAD_SHA:-HEAD}" "origin/$b" 2>/dev/null) || continue
        f=$(git diff --name-only "$mb" "${HEAD_SHA:-HEAD}" 2>/dev/null) || continue
        if [ -z "$base" ] || [ "$(printf '%s\n' "$f" | grep -c .)" -lt "$(printf '%s\n' "$files" | grep -c .)" ]; then files="$f"; base="$b@${mb:0:8}"; baseSha="$mb"; fi
    done
    if [ -z "$base" ]; then
        scenarios=ALL; server=true; why="$why; no merge base with $integration or ladder: everything"
    else
        map_files_to_scenarios
        why="$why; $(printf '%s\n' "$files" | grep -c .) files changed against $base"
    fi
else
    scenarios=ALL; server=true
fi
if [ "$tier" = batch ]; then
    fifth_fallback=false; fifth_source=""
    script="$(dirname "$0")/fifth_baseline.sh"
    if [ -f "$script" ]; then
        k=$(bash "$script" next 2>/dev/null); rc=$?
        if [ "$rc" = 0 ] && [[ "$k" =~ ^[0-4]$ ]]; then fifth="$k"; fifth_source="fifth_baseline.sh next"
        elif [ "$rc" = 1 ] && [ -z "$k" ]; then
            # next prints nothing and exits 1 when all five are already green: not a failure
            fifth=$(( $(date -u +%s) / 86400 % 5 )); fifth_source="UTC day % 5 fallback: all five fifths are already green, so next printed nothing and exited 1 (not a failure)"
        else
            fifth=$(( $(date -u +%s) / 86400 % 5 )); fifth_fallback=true
            fifth_source="UTC day % 5 fallback: fifth_baseline.sh next failed (exit $rc, output '$k'): this run never posts self-hosted/passed"
        fi
    else
        fifth=$(( $(date -u +%s) / 86400 % 5 )); fifth_fallback=true
        fifth_source="UTC day % 5 fallback: tools/ci/fifth_baseline.sh is missing: this run never posts self-hosted/passed"
    fi
    last=""
    batch_unknown=false
    if [ -n "$head" ]; then
        # (#5455) One API call for the last 50 runs, not a scan of the last 20 commits for a passing marker
        # (about 90 merges a day, so the passing commit is usually further back). The runs API does not expose
        # the dispatch inputs, so a batch run cannot be told from an affected/full one: use the newest finished
        # run on the integration branch that is not this run and whose head is an ancestor of HEAD, with
        # conclusion success, failure or timed_out (a cancelled run covers nothing and shortens no range).
        runs=$(gh api "repos/$repo/actions/workflows/selfhosted.yml/runs?per_page=50" \
            --jq "[.workflow_runs[] | select(.status == \"completed\" and .id != ${GITHUB_RUN_ID:-0} and .head_branch == \"$integration\" and (.conclusion == \"success\" or .conclusion == \"failure\" or .conclusion == \"timed_out\"))] | .[] | \"\(.head_sha) \(.id) \(.conclusion)\"" 2>/dev/null || true)
        while read -r rsha rid rconclusion; do
            [ -n "${rsha:-}" ] && [ "$rid" != "${GITHUB_RUN_ID:-0}" ] && [ "$rsha" != "$head" ] || continue
            case "${rconclusion:-}" in success|failure|timed_out) ;; *) continue ;; esac
            if git merge-base --is-ancestor "$rsha" "${HEAD_SHA:-HEAD}" 2>/dev/null; then last="$rsha"; break; fi
        done <<< "$runs"
    fi
    if [ -n "$last" ]; then
        files=$(git diff --name-only "$last" "${HEAD_SHA:-HEAD}")
        baseSha="$last"
        map_files_to_scenarios
        batch_affected="$scenarios"
        why="$why; batch_affected from ${last:0:8}..${head:0:8}: newest completed run on $integration (any conclusion; the runs API does not expose the dispatch tier, so a batch run cannot be told from an affected/full one)"
    else
        batch_affected=""
        batch_unknown=true
        why="$why; no completed run on $integration found: affected set unknown"
    fi
    scenarios=ALL; server=true
fi
# (#2706) A PR's run needs the GPU job only for the GPU check (shader, terrain, fluid, render or build changes:
# tools/ci/gpu_changes.sh against the merge base), affected scenarios or the server tests: gpu=false and nothing else
# to run skips the runner entirely.
gpu=true
if [ "$tier" = affected ] && [ -n "${baseSha:-}" ]; then
    g=$(EVENT=push BEFORE="$baseSha" AFTER="${HEAD_SHA:-HEAD}" GITHUB_OUTPUT=/dev/null GITHUB_STEP_SUMMARY="" bash "$(dirname "$0")/gpu_changes.sh" 2>/dev/null |
        sed -n 's/^GPU steps: \([a-z]*\).*/\1/p')
    [ "$g" = false ] && gpu=false
fi
{
    echo "tier=$tier"
    echo "gpu=$gpu"
    echo "skip=$skip"
    echo "scenarios=$scenarios"
    echo "server=$server"
    echo "regression=$regression"
    echo "sha=$head" # (the `passed` job posts self-hosted/passed on it)
    echo "base=${baseSha:-}" # (the affected tier: the merge base, so the GPU check is gated on the PR's own changes)
    echo "fifth=$fifth"
    echo "fifth_fallback=${fifth_fallback:-false}"
    echo "batch_affected=$batch_affected"
    echo "run_date=$(date -u +%F)"
} >> "$out"
line="CI tier: **$tier**$([ $skip = true ] && echo ' (skipped)') - $why. Scenarios: ${scenarios:-none}; server and join tests: $server; GPU check: $gpu; regression: $regression"
if [ "$tier" = batch ]; then line="$line; fifth $((fifth + 1)) of 5 (${fifth_source:-UTC day % 5 fallback})"; fi
echo "$line"
echo "$line" >> "$summary"
if [ "$tier" = batch ] && [ "${batch_unknown:-false}" = true ]; then
    echo "batch_affected range unknown: no finished batch run found" >> "$summary"
fi
# (#2706) a repeat of a failed run fails too (see above)
if [ "${dup#* }" = failure ]; then echo "::error::${head:0:8} already failed in run ${dup% *}; dispatch with force=true to run it again"; exit 1; fi
exit 0
