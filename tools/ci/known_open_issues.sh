#!/bin/bash
# (#4793) Static check 25: every non-comment line of known_failures.txt points at an OPEN issue, except a
# line whose bracket tag includes `baseline` (e.g. "[Water, until never, baseline]"; the note text is not
# matched). A closed issue is an error only when the diff touches this file (second argument 1); otherwise
# it is a warning, so one closed issue does not turn every PR red. A gh failure is never an error: after
# one retry it is a warning. Offline-safe like reservation_clash.sh: without gh (or a usable token) the
# check is skipped with a note instead of failing.
#
#   tools/ci/known_open_issues.sh [FILE] [TOUCHED]   FILE defaults to tools/ci/known_failures.txt, TOUCHED to 0
set -uo pipefail
export LC_ALL=C
REPO_DIR="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$REPO_DIR"
FILE="${1:-tools/ci/known_failures.txt}"
TOUCHED="${2:-0}"
GH_REPO="${GH_REPO:-DKoelzer01/RaylibGame}"

[ -f "$FILE" ] || { echo "known_open_issues: no $FILE"; exit 0; }
[ "${KNOWN_OPEN_ISSUES:-}" != 0 ] || { echo "known_open_issues: skipped (KNOWN_OPEN_ISSUES=0)"; exit 0; }
if ! command -v gh > /dev/null; then
    echo "known_open_issues: skipped (no gh on PATH)"
    exit 0
fi
if ! gh auth status > /dev/null 2>&1 && [ -z "${GH_TOKEN:-}" ]; then
    echo "known_open_issues: skipped (gh auth status failed, no GH_TOKEN)"
    exit 0
fi

declare -A state_cache=()
checked=0 skipped=0 closed=0 unknown=0 failed_queries=0 bad=0 lineno=0
unknown_warnings=()
while IFS= read -r line || [ -n "$line" ]; do
    lineno=$((lineno + 1))
    [[ "$line" =~ ^[[:space:]]*($|#) ]] && continue
    IFS='|' read -r _pat issue note <<< "$line"
    issue="${issue#"${issue%%[![:space:]]*}"}"; issue="${issue%"${issue##*[![:space:]]}"}"
    if ! [[ "$issue" =~ ^#[0-9]+$ ]]; then
        echo "::error file=$FILE,line=$lineno::known failure issue field is not #<digits>: '$issue'"
        bad=$((bad + 1)); continue
    fi
    # Exempt only on a `baseline` item in the note's bracket tag, e.g. "[Water, until never, baseline]".
    # The note text is never matched, so prose like "baseline read/write" does not exempt.
    if [[ "${note:-}" =~ ^[[:space:]]*\[([^\]]*)\] ]]; then
        bracket="${BASH_REMATCH[1]}"
        IFS=',' read -ra tags <<< "$bracket"
        for tag in "${tags[@]}"; do
            tag="${tag#"${tag%%[![:space:]]*}"}"; tag="${tag%"${tag##*[![:space:]]}"}"
            if [ "$tag" = baseline ]; then skipped=$((skipped + 1)); continue 2; fi
        done
    fi
    n="${issue#\#}"
    if [ -z "${state_cache[$n]+set}" ]; then
        # gh api returns .state lowercase ("open"/"closed"); normalise before comparing.
        query_state() { gh api "repos/$GH_REPO/issues/$n" -q .state 2> /dev/null | tr '[:lower:]' '[:upper:]' || true; }
        state="$(query_state)"
        # A transient failure after auth must not pass silently: retry once, then a warning.
        if [ "$state" != OPEN ] && [ "$state" != CLOSED ]; then state="$(query_state)"; fi
        state_cache[$n]="${state:-UNKNOWN}"
        checked=$((checked + 1))
        [ "$state" != OPEN ] && [ "$state" != CLOSED ] && failed_queries=$((failed_queries + 1))
    fi
    if [ "${state_cache[$n]}" = CLOSED ]; then
        closed=$((closed + 1))
        # Error only when this diff touches the file; otherwise warn, so one closed issue
        # does not turn every open PR red.
        if [ "$TOUCHED" = 1 ]; then
            bad=$((bad + 1))
            echo "::error file=$FILE,line=$lineno::known failure points at closed issue #$n (remove the line or point it at an open issue)"
        else
            echo "::warning file=$FILE,line=$lineno::known failure points at closed issue #$n (remove the line or point it at an open issue)"
        fi
    elif [ "${state_cache[$n]}" != OPEN ]; then
        # gh failure is never an error: GitHub being slow is no fault of the PR.
        unknown=$((unknown + 1))
        unknown_warnings+=("::warning file=$FILE,line=$lineno::state of issue #$n unknown (gh api failed)")
    fi
done < "$FILE"
# If every query failed, one warning for the run instead of one per line.
if [ "$checked" -gt 0 ] && [ "$failed_queries" -eq "$checked" ]; then
    echo "::warning file=$FILE::no issue state readable, $unknown line(s) not checked; does the job's token have issues: read?"
elif [ "${#unknown_warnings[@]}" -gt 0 ]; then
    printf '%s\n' "${unknown_warnings[@]}"
fi
summary="known_open_issues: $checked issue(s) checked, $skipped baseline-skipped, $closed closed, $unknown unknown"
[ "$skipped" -gt 0 ] && summary="$summary; baseline-skipped lines not queried"
echo "$summary"
[ "$bad" -eq 0 ]
