#!/bin/bash
# check_rule_numbers.sh (#4510): the workflow's numbers live in docs/rules/limits.json; the prose that states them
# (protocol.md, sessions.md, the requester checklist, the allowlist, CLAUDE.md) must agree. Static check 19.
#
# Each rule below is: file <TAB> ERE pattern with one group per number <TAB> limits.json keys in group order.
#   key forms: a.b.c (a value; array items by index), a.b/1000 (divided), a.b+1 (plus one), - (group not checked)
#   - a pattern that matches with different numbers: an error (the doc and limits.json disagree; change both in one PR)
#   - a pattern that no longer matches: a warning (the sentence was reworded: update its rule here)
# Patterns are matched against the file with line breaks folded to spaces, so a sentence may wrap.
# Exit 1 on any error. Prints ::error / ::warning annotations for GitHub Actions. No python, no jq: limits.json is read
# by the awk below, which needs one value per line (the file's indented layout).
#
#   bash tools/ci/check_rule_numbers.sh [repo root, default .]
cd "${1:-.}" || exit 1
LIMITS=docs/rules/limits.json
P=docs/delegates/protocol.md S=docs/notes/sessions.md RC=docs/delegates/requester-checklist.md
AL=docs/delegates/allowlist.md CL=CLAUDE.md
SP='[[:space:]]+'

RULES="$P	one batch holds \*\*at most ([0-9]+) chunks\*\*	envelope.chunks_per_batch_cap
$P	\`budget:\` is the job cap, default ([0-9]+)	envelope.budget_default
$P	\(\`status: split\`, ([0-9]+)-([0-9]+) parts\)	- envelope.split_parts_max
$P	a chunk spec is at most \*\*([0-9,]+) characters\*\*	chunk.spec_chars_target
$P	a diff of about ([0-9]+) lines \(code_worker refuses over ([0-9]+)\)	chunk.diff_lines_target chunk.diff_lines_refused
$P	chunk; ([0-9,]+)${SP}is refused	chunk.spec_chars_refused
$P	\`<job id> ([a-z]+) \\\\\| ([a-z]+) \\\\\| ([a-z]+) \\\\\| ([a-z]+):	review.verdicts.0 review.verdicts.1 review.verdicts.2 review.verdicts.3
$P	the code reads \`unclear\` as \`unsure\` until ([0-9]{4}-[0-9]{2}-[0-9]{2})	review.verdict_aliases_until
$P	needs \`## Owns\` \(([0-9]+)-([0-9]+) files\)	- direct.owns_files_max
$P	at most ([0-9]+) tries, about ([0-9]+) changed lines	direct.tries_max direct.diff_lines_max
$RC	refuses a budget over ([0-9]+) jobs \(([0-9]+)-([0-9]+) warn until ([0-9]{4}-[0-9]{2}-[0-9]{2})\)	envelope.budget_cap envelope.budget_cap+1 envelope.budget_warn_max envelope.budget_warn_until
$RC	aims to keep ([0-9]+)-([0-9]+) delegates queued${SP}ahead	queue.lane_ahead_target_min queue.lane_ahead_target_max
$RC	caps it at ([0-9]+) queued or running per lane, ([0-9]+) for a focus	queue.lane_cap queue.focus_lane_cap
$AL	at most ([0-9]+) waiting per${SP}batch and ([0-9]+) over all delegate batches	jobs.waiting_per_batch_cap jobs.waiting_total_cap
$S	queue cap \(([0-9]+) per lane, ([0-9]+) for a focus lane\)	queue.lane_cap queue.focus_lane_cap
$S	headless lane sessions start with \`claude --autocompact ([0-9]+)\`	context.headless_autocompact_tokens
$S	\(the Planner, Infra\) restart at ([0-9]+)K	context.interactive_restart_tokens/1000
$CL	\(the Planner, Infra\) restart at ([0-9]+)K, between tasks only; headless lane sessions compact in${SP}place at ([0-9]+)K	context.interactive_restart_tokens/1000 context.headless_autocompact_tokens/1000
$CL	subagent ([0-9]+)K handoff	context.subagent_handoff_tokens/1000
$AL	--autocompact ([0-9]+)[[:space:]]	context.delegate_autocompact_tokens"

# limits.json -> "a.b.c=value" lines (strings unquoted; array items by index)
flatten() {
    tr -d '\r' < "$LIMITS" | awk '
    function path(k,   i, p) { p = ""; for (i = 1; i <= d; i++) p = p stack[i] "."; return p k }
    function val(v) { sub(/,[[:space:]]*$/, "", v); gsub(/^[[:space:]]+|[[:space:]]+$/, "", v); gsub(/^"|"$/, "", v); return v }
    {
        line = $0; sub(/^[[:space:]]+/, "", line)
        if (line == "" ) next
        if (line ~ /^[}\]]/) { if (d > 0) d--; else closed = 1; next }
        if (line ~ /^\{$/ && d == 0 && !started) { started = 1; next }
        if (match(line, /^"[^"]*"[[:space:]]*:[[:space:]]*/)) {
            key = substr(line, 2, index(substr(line, 2), "\"") - 1); rest = substr(line, RLENGTH + 1)
            if (rest ~ /^[{[]$/) { stack[++d] = key; isarr[d] = (rest == "["); idx[d] = 0; next }
            if (rest ~ /^(\{\}|\[\]),?$/) next
            print path(key) "=" val(rest); next
        }
        if (d > 0 && isarr[d]) { print path(idx[d]++) "=" val(line); next }
        print "BAD " NR ": " $0; bad = 1
    }
    END { if (d != 0 || !closed) { print "BAD unbalanced"; bad = 1 } exit bad }'
}
FLAT=$(flatten) || { echo "::error file=$LIMITS::static check 19: $LIMITS: the reader needs one value per line: $(printf '%s\n' "$FLAT" | grep '^BAD' | head -1)"; exit 1; }

value() { # key form -> value, or empty if missing
    local k=$1 op="" n="" v
    case $k in */*) op=/; n=${k#*/}; k=${k%/*} ;; *+*) op=+; n=${k#*+}; k=${k%+*} ;; esac
    v=$(printf '%s\n' "$FLAT" | grep -m1 -F "$k=" | grep -E "^${k//./\\.}=" | cut -d= -f2-)
    [ -z "$v" ] && return
    case $op in /) echo $((v / n)) ;; +) echo $((v + n)) ;; *) echo "$v" ;; esac
}

errors=0 warnings=0 n=0
while IFS=$'\t' read -r f re keys; do
    [ -z "$f" ] && continue
    n=$((n + 1))
    if [ ! -f "$f" ]; then echo "::warning file=$f::static check 19: $f missing"; warnings=$((warnings + 1)); continue; fi
    orig=$(tr -d '\r' < "$f"); flat=${orig//$'\n'/ }
    if ! [[ $flat =~ $re ]]; then
        echo "::warning file=$f::static check 19: no longer states the rule /${re:0:60}/ - update tools/ci/check_rule_numbers.sh"
        warnings=$((warnings + 1)); continue
    fi
    m=("${BASH_REMATCH[@]}")
    pre=${flat%%"${m[0]}"*}; before=${orig:0:${#pre}}; nl=${before//[!$'\n']/}; line=$(( ${#nl} + 1 ))
    i=0
    for k in $keys; do
        i=$((i + 1)); [ "$k" = - ] && continue
        got=${m[$i]//,/}; want=$(value "$k")
        if [ -z "$want" ]; then
            echo "::error file=$LIMITS::static check 19: $LIMITS has no ${k%%[/+]*} (rule in $f line $line)"; errors=$((errors + 1))
        elif [ "$got" != "$want" ]; then
            echo "::error file=$f,line=$line::static check 19: says $got where $LIMITS ${k%%[/+]*} is $want: change both in one PR"
            errors=$((errors + 1))
        fi
    done
done <<< "$RULES"
echo "check_rule_numbers: $n rules, $errors error(s), $warnings warning(s)"
[ "$errors" -eq 0 ]
