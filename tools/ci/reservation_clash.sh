#!/bin/bash
# (#2009) Static check 7: a kSaveVersion or kErosionBakeVersion number this branch reserves in tools/ci/protocol_reservations.txt
# must not be reserved for another issue on the other integration base or in an open PR. Check 6 reads only this
# branch's own copy, so #2006 (into ladder) and #2008 (into staging) both took kNetProtocol 56. (The network protocol
# needs no number since #5619: src/engine/protocol/.)
#
#   tools/ci/reservation_clash.sh [BASE]   BASE = the commit to compare against: only lines added since BASE count as
#                                          this branch's (a clash among them is an error); without BASE every line is
#                                          checked and a clash is a warning
#
# Sources: origin/staging and origin/ladder (fetched; at depth 1 only in a shallow clone), and the lines that open PRs (any base, stacked ones too: #2226) add to
# the file (GitHub API; needs gh with a token, else that part is skipped with a note). A number reserved twice for the
# same issue is no clash (a sync between the bases repeats lines). Prints ::error / ::warning lines; exit 1 on an error.
set -uo pipefail
export LC_ALL=C
REPO_DIR="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$REPO_DIR"
RES=tools/ci/protocol_reservations.txt
BASE="${1:-}"
GH_REPO="${GH_REPO:-DKoelzer01/RaylibGame}"
[ -f "$RES" ] || { echo "reservation_clash: no $RES"; exit 0; }

# "<key>\t<issue>\t<line>" for each reservation line: key = "save <n>" or "erosion <n>"
parse() {
    tr -d '\r' | sed -nE 's/^\+?[[:space:]]*((save|erosion)[[:space:]]+[0-9]+)[[:space:]]*\|[^|]*\|[[:space:]]*(#[0-9]+)[[:space:]]*\|.*$/\1\t\3\t&/p' |
        grep -v '(unused)' | sed -E 's/^(save|erosion)[[:space:]]+/\1 /; s/\t\+/\t/'
}

mine_all="$(parse < "$RES")"
if [ -n "$BASE" ]; then
    base_lines="$(git show "$BASE:$RES" 2>/dev/null | parse)"
    mine="$(grep -vxF -f <(printf '%s\n' "${base_lines:-#none}") <<< "$mine_all" || true)"
    level=error
else
    mine="$mine_all"; level=warning
fi
[ -n "$mine" ] || { echo "reservation_clash: this branch adds no reservation"; exit 0; }

depth=""; [ "$(git rev-parse --is-shallow-repository 2>/dev/null)" = true ] && depth="--depth=1"
others=""
for b in staging; do # (#2381: the ladder branch is retired)
    # (#2009 incident) --depth only in a clone that is already shallow: a depth fetch into a full clone makes it shallow
    # (the shared repo lost its history this way on 2026-11-27 and every merge of origin/staging failed)
    git fetch -q --no-tags $depth origin "$b" 2>/dev/null
    lines="$(git show "origin/$b:$RES" 2>/dev/null | parse)"
    [ -n "$lines" ] && others+="$(sed "s/\$/\torigin\/$b/" <<< "$lines")"$'\n'
done
notes=""
if command -v gh > /dev/null && gh auth status > /dev/null 2>&1 || [ -n "${GH_TOKEN:-}" ]; then
    self="${PR_NUMBER:-}"
    # (#2226) every open PR, whatever its base: a stacked PR (based on another PR's branch) reserves numbers too, and its
    # files are diffed against that branch, so only its own lines come in
    for n in $(gh api --paginate "repos/$GH_REPO/pulls?state=open&per_page=100" -q '.[].number' 2>/dev/null); do
        [ "$n" = "$self" ] && continue
        patch="$(gh api "repos/$GH_REPO/pulls/$n/files?per_page=100" \
            -q ".[] | select(.filename == \"$RES\") | .patch" 2>/dev/null)"
        [ -n "$patch" ] || continue
        lines="$(grep -E '^\+[^+]' <<< "$patch" | parse)"
        [ -n "$lines" ] && others+="$(sed "s/\$/\tPR #$n/" <<< "$lines")"$'\n'
    done
else
    notes="open PRs not checked (no gh token)"
fi

clashes=0
while IFS=$'\t' read -r key issue line; do
    [ -n "$key" ] || continue
    hits="$(awk -F'\t' -v k="$key" -v i="$issue" '$1 == k && $2 != i {print $4 " (" $2 ")"}' <<< "$others" | sort -u | paste -sd ';' -)"
    if [ -n "$hits" ]; then
        what="kSaveVersion ${key#save }"
        [[ "$key" == erosion* ]] && what="kErosionBakeVersion ${key#erosion }"
        echo "::$level file=$RES::static check 7: $what is reserved here for $issue and also in $hits: take the next free number (#2009)"
        clashes=$((clashes + 1))
    fi
done <<< "$mine"
echo "reservation_clash: $(wc -l <<< "$mine") reservation(s) checked, $clashes clash(es)${notes:+; $notes}"
[ "$clashes" -eq 0 ] || [ "$level" != error ]
