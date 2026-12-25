#!/usr/bin/env bash
set -u
repo="${GITHUB_REPOSITORY:-DKoelzer01/RaylibGame}"

# Print "context state" lines for one commit, newest first.
# A gh failure is an error, never green.
fetch_statuses() {
    gh api "repos/$repo/commits/$1/statuses?per_page=100" --jq '.[] | "\(.context) \(.state)"'
}

# Echo the baseline commit sha for $1, or nothing if there is none.
# Return 1 only on a gh/git error.
find_baseline() {
    local sha="$1" commit statuses first_state
    local -a commits
    commits=$(git rev-list --first-parent "$sha") || return 1
    # shellcheck disable=SC2206
    commits=($commits)
    for commit in "${commits[@]}"; do
        statuses=$(fetch_statuses "$commit") || return 1
        first_state=$(printf '%s\n' "$statuses" | awk '$1 == "self-hosted/passed" { print $2; exit }')
        if [ "$first_state" = "success" ]; then
            printf '%s\n' "$commit"
            return 0
        fi
    done
    return 0
}

# Return 0 if fifth $2 is green after the baseline for $1, 1 if not green,
# 2 on a gh/git error.
is_green_after_baseline() {
    local sha="$1" k="$2" baseline commit statuses first_state
    local -a commits
    baseline=$(find_baseline "$sha") || return 2
    # No baseline: greens before any passed commit prove nothing, so count none.
    [ -n "$baseline" ] || return 1
    commits=$(git rev-list --first-parent "$sha") || return 2
    # shellcheck disable=SC2206
    commits=($commits)
    for commit in "${commits[@]}"; do
        if [ -n "$baseline" ] && [ "$commit" = "$baseline" ]; then
            break
        fi
        statuses=$(fetch_statuses "$commit") || return 2
        first_state=$(printf '%s\n' "$statuses" | awk -v ctx="self-hosted/fifth-$k" '$1 == ctx { print $2; exit }')
        if [ -n "$first_state" ]; then
            if [ "$first_state" = "success" ]; then
                return 0
            fi
            return 1
        fi
    done
    return 1
}

record() {
    local sha="$1" k="$2" word="$3" state description
    case "$k" in
        0|1|2|3|4) ;;
        *) exit 2 ;;
    esac
    case "$word" in
        green) state=success; description=green ;;
        red) state=failure; description=red ;;
        *) exit 2 ;;
    esac
    gh api -X POST "repos/$repo/statuses/$sha" -f "context=self-hosted/fifth-$k" -f "state=$state" -f "description=$description"
}

next() {
    local sha="${HEAD_SHA:-HEAD}" k rc
    for k in 0 1 2 3 4; do
        is_green_after_baseline "$sha" "$k"
        rc=$?
        if [ "$rc" -eq 2 ]; then
            exit 2
        fi
        if [ "$rc" -ne 0 ]; then
            printf '%s\n' "$k"
            exit 0
        fi
    done
    exit 1
}

ready() {
    local sha="$1" k rc
    for k in 0 1 2 3 4; do
        is_green_after_baseline "$sha" "$k"
        rc=$?
        if [ "$rc" -ne 0 ]; then
            exit 1
        fi
    done
    exit 0
}

case "${1:-}" in
    record)
        [ "$#" -eq 4 ] || exit 2
        record "$2" "$3" "$4"
        ;;
    next)
        next
        ;;
    ready)
        [ "$#" -eq 2 ] || exit 2
        ready "$2"
        ;;
    *)
        exit 2
        ;;
esac
