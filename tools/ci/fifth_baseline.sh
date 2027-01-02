#!/usr/bin/env bash
set -u
repo="${GITHUB_REPOSITORY:-DKoelzer01/RaylibGame}"

# Print "context state" lines for one commit, newest first.
# A gh failure is an error, never green.
fetch_statuses() {
    gh api "repos/$repo/commits/$1/statuses?per_page=100" --jq '.[] | "\(.context) \(.state)"'
}

# Compute the baseline and all five fifths for $1 once.
# Sets GREEN[k] (1 if green) and POS[k] (first-parent position of the
# deciding status, or -1 if never-run). Return 1 on any gh/git error.
collect() {
    local sha="$1" head created status first_state commit k i
    local -a commits ancestor_heads run_lines changed targets
    local -A pos_of run_created fetched
    local baseline="" oldest=""
    local -A statuses
    local out line pattern rest t file green_commit="" n
    local -a map_lines

    out=$(git rev-list --first-parent "$sha") || return 1
    commits=()
    while IFS= read -r line; do
        [ -n "$line" ] && commits+=("$line")
    done <<< "$out"
    for ((i = 0; i < ${#commits[@]}; i++)); do
        pos_of[${commits[i]}]=$i
    done

    out=$(gh api "repos/$repo/actions/workflows/selfhosted.yml/runs?per_page=50&status=completed" --jq '.workflow_runs[] | "\(.head_sha) \(.created_at) \(.status)"') || return 1
    run_lines=()
    while IFS= read -r line; do
        [ -n "$line" ] && run_lines+=("$line")
    done <<< "$out"
    for line in "${run_lines[@]}"; do
        read -r head created status <<< "$line"
        if [ -z "${run_created[$head]:-}" ]; then
            run_created[$head]="$created"
        fi
        if [ -z "$oldest" ] || [[ "$created" < "$oldest" ]]; then
            oldest="$created"
        fi
    done

    ancestor_heads=()
    for line in "${run_lines[@]}"; do
        read -r head created status <<< "$line"
        case " ${ancestor_heads[*]:-} " in *" $head "*) continue ;; esac
        git merge-base --is-ancestor "$head" "$sha" || continue
        ancestor_heads+=("$head")
    done
    case " ${ancestor_heads[*]:-} " in *" $sha "*) ;; *) ancestor_heads+=("$sha") ;; esac
    for head in "${ancestor_heads[@]}"; do
        statuses[$head]=$(fetch_statuses "$head") || return 1
        fetched[$head]=1
    done

    for head in "${ancestor_heads[@]}"; do
        first_state=$(printf '%s\n' "${statuses[$head]}" | awk '$1 == "self-hosted/passed" { print $2; exit }')
        if [ "$first_state" = "success" ]; then
            baseline="$head"
            break
        fi
    done

    GREEN=()
    POS=()
    for k in 0 1 2 3 4; do
        GREEN[$k]=0
        POS[$k]=-1
        for ((i = 0; i < ${#commits[@]}; i++)); do
            commit=${commits[i]}
            if [ -n "$baseline" ] && [ "$commit" = "$baseline" ]; then
                break
            fi
            [ -n "${fetched[$commit]:-}" ] || continue
            first_state=$(printf '%s\n' "${statuses[$commit]}" | awk -v ctx="self-hosted/fifth-$k" '$1 == ctx { print $2; exit }')
            [ -n "$first_state" ] || continue
            POS[$k]=$i
            if [ "$first_state" = "success" ]; then
                if [ -z "$baseline" ]; then
                    # No baseline: the target sha always counts; other heads
                    # need a run_created entry at or after the oldest run.
                    if [ "$commit" = "$sha" ] || { [ -n "${run_created[$commit]:-}" ] && [[ "${run_created[$commit]}" > "$oldest" || "${run_created[$commit]}" = "$oldest" ]]; }; then
                        GREEN[$k]=1
                    fi
                else
                    GREEN[$k]=1
                fi
                if [ "${GREEN[$k]}" -eq 1 ] && is_stale "$commit" "$sha"; then
                    GREEN[$k]=0
                fi
            fi
            break
        done
    done
    # Report ALL-mapped changes since a green, when not stale.
    if [ -n "${GITHUB_STEP_SUMMARY:-}" ]; then
        for k in 0 1 2 3 4; do
            [ "${GREEN[$k]}" -eq 1 ] || continue
            # Find the green commit for this fifth (first success before any
            # deciding status, as decided above).
            green_commit=""
            for ((i = 0; i < ${#commits[@]}; i++)); do
                commit=${commits[i]}
                if [ -n "$baseline" ] && [ "$commit" = "$baseline" ]; then break; fi
                [ -n "${fetched[$commit]:-}" ] || continue
                first_state=$(printf '%s\n' "${statuses[$commit]}" | awk -v ctx="self-hosted/fifth-$k" '$1 == ctx { print $2; exit }')
                [ -n "$first_state" ] || continue
                [ "$first_state" = "success" ] && green_commit="$commit"
                break
            done
            [ -n "$green_commit" ] || continue
            n=$(count_all_changes "$green_commit" "$sha") || continue
            [ "$n" -gt 0 ] && printf '%s changes mapped to ALL since fifth %s'\''s green\n' "$n" "$k" >> "$GITHUB_STEP_SUMMARY"
        done
    fi
    return 0
}

# Write a stale reason line: to $GITHUB_STEP_SUMMARY when set, else stderr.
stale_note() {
    if [ -n "${GITHUB_STEP_SUMMARY:-}" ]; then
        printf '%s\n' "$1" >> "$GITHUB_STEP_SUMMARY"
    else
        printf '%s\n' "$1" >&2
    fi
}

# Return 0 if $1..$2 changed a file matching a pattern in
# fifth_stale_files.txt (one extended regex per line). Fail closed:
# a missing stale file or a failing git diff also returns 0 (stale).
is_stale() {
    local green="$1" sha="$2" stale_file
    stale_file="$(dirname "$0")/fifth_stale_files.txt"
    if [ ! -f "$stale_file" ]; then
        stale_note "is_stale: fifth_stale_files.txt missing; treating green $green as stale"
        return 0
    fi
    local -a changed
    local out line pattern file
    if ! out=$(git diff --name-only "$green" "$sha"); then
        stale_note "is_stale: git diff $green..$sha failed; treating green $green as stale"
        return 0
    fi
    changed=()
    while IFS= read -r line; do
        [ -n "$line" ] && changed+=("$line")
    done <<< "$out"
    while IFS= read -r pattern; do
        case "$pattern" in ''|'#'*) continue ;; esac
        for file in "${changed[@]}"; do
            [[ "$file" =~ $pattern ]] && return 0
        done
    done < "$stale_file"
    return 1
}

# Print the count of first-parent commits in $1..$2 (exclusive of $1)
# touching a file matching a scenario_map.txt pattern whose targets
# include ALL or MAIN (MAIN expands to ALL in ci_plan.sh).
count_all_changes() {
    local green="$1" sha="$2" map_file
    map_file="$(dirname "$0")/scenario_map.txt"
    [ -f "$map_file" ] || return 1
    local -a commits map_lines targets changed
    local out line pattern rest t file count=0 c has_all
    out=$(git rev-list --first-parent --reverse "$green..$sha") || return 1
    commits=()
    while IFS= read -r line; do
        [ -n "$line" ] && commits+=("$line")
    done <<< "$out"
    map_lines=()
    while IFS= read -r line; do
        map_lines+=("$line")
    done < "$map_file"
    for c in "${commits[@]}"; do
        if git rev-parse -q --verify "$c^1" >/dev/null 2>&1; then
            out=$(git diff --name-only "$c^1" "$c") || return 1
        else
            out=$(git diff-tree --no-commit-id --name-only -r "$c") || return 1
        fi
        changed=()
        while IFS= read -r line; do
            [ -n "$line" ] && changed+=("$line")
        done <<< "$out"
        for line in "${map_lines[@]}"; do
            case "$line" in ''|'#'*) continue ;; esac
            pattern="${line%% | *}"
            rest="${line#* | }"
            [ "$rest" = "$line" ] && continue
            for file in "${changed[@]}"; do
                [[ "$file" =~ $pattern ]] || continue
                has_all=0
                local IFS=','
                # shellcheck disable=SC2206
                targets=($rest)
                unset IFS
                for t in "${targets[@]}"; do
                    t="${t#"${t%%[![:space:]]*}"}"
                    t="${t%"${t##*[![:space:]]}"}"
                    if [ "$t" = "ALL" ] || [ "$t" = "MAIN" ]; then
                        has_all=1
                        break
                    fi
                done
                if [ "$has_all" -eq 1 ]; then
                    count=$((count + 1))
                    break 2
                fi
            done
        done
    done
    printf '%s\n' "$count"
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
    local sha="${HEAD_SHA:-HEAD}" k best_k="" best_pos=-2
    collect "$sha" || exit 2
    for k in 0 1 2 3 4; do
        [ "${GREEN[$k]}" -eq 1 ] || break
        [ "$k" = "4" ] && exit 1
    done
    # Never-run fifths first (lowest k), then largest deciding position.
    for k in 0 1 2 3 4; do
        if [ "${GREEN[$k]}" -ne 1 ] && [ "${POS[$k]}" -eq -1 ]; then
            printf '%s\n' "$k"
            exit 0
        fi
    done
    for k in 0 1 2 3 4; do
        [ "${GREEN[$k]}" -eq 1 ] && continue
        if [ "${POS[$k]}" -gt "$best_pos" ]; then
            best_pos=${POS[$k]}
            best_k="$k"
        fi
    done
    printf '%s\n' "$best_k"
    exit 0
}

ready() {
    local sha="$1" k
    collect "$sha" || exit 1
    for k in 0 1 2 3 4; do
        [ "${GREEN[$k]}" -eq 1 ] || exit 1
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
