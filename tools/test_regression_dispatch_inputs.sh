#!/usr/bin/env bash
# Checks the workflow_dispatch no_render / regression_filter inputs and their
# wiring in .github/workflows/selfhosted.yml (grep/awk-based, no YAML parser).
set -u
cd "$(dirname "$0")/.."
f=.github/workflows/selfhosted.yml
fail=0
check() { # description, command...
  local desc="$1"; shift
  if "$@"; then echo "ok: $desc"; else echo "FAIL: $desc"; fail=1; fi
}
# Extract one input's own block: from its line to the next sibling input line.
block() { # input name -> stdout
  awk -v name="      $1:" '$0 == name { inb = 1; print; next }
    inb && /^      [a-z_]+:/ { exit } inb { print }' "$f"
}
no_render_block=$(block no_render)
filter_block=$(block regression_filter)
# A block must be non-empty, carry its own type/default, and not the other's.
assert_block() { # name, block, wanted-type, wanted-default, other-type, other-default
  case "$2" in *"$3"*) ;; *) echo "FAIL: $1 block missing $3"; fail=1 ;; esac
  case "$2" in *"$4"*) ;; *) echo "FAIL: $1 block missing $4"; fail=1 ;; esac
  case "$2" in *"$5"*) echo "FAIL: $1 block contains $5"; fail=1 ;; esac
  case "$2" in *"$6"*) echo "FAIL: $1 block contains $6"; fail=1 ;; esac
}
assert_block no_render "$no_render_block" "type: boolean" "default: false" "type: string" 'default: ""'
assert_block regression_filter "$filter_block" "type: string" 'default: ""' "type: boolean" "default: false"
check "no_render block present" test -n "$no_render_block"
check "regression_filter block present" test -n "$filter_block"
check "exact matrix line" grep -qF "shard: \${{ fromJSON(github.event_name == 'workflow_dispatch' && inputs.regression_filter != '' && '[1]' || '[1,2,3,4,5,6,7,8]') }}" "$f"
# The regression job's if: (next if: after the job header) must not use matrix.shard.
reg_if=$(awk '/^  regression:/ { injob = 1 } injob && /if:/ { print; exit }' "$f")
check "regression job if present" test -n "$reg_if"
case "$reg_if" in *matrix.shard*) echo "FAIL: regression job if uses matrix.shard"; fail=1 ;; *) echo "ok: regression job if has no matrix.shard" ;; esac
gate="&& (github.event_name != 'workflow_dispatch' || (inputs.regression_filter == '' && !inputs.no_render))"
count=$(grep -cF "$gate" "$f")
if [ "$count" -ge 2 ]; then echo "ok: passed gate clause occurs $count times (>= 2)"; else echo "FAIL: passed gate clause occurs $count times (< 2)"; fail=1; fi
# Placement: in the passed job's if: (up to runs-on:) the gate must precede the batch arm,
# or a batch dispatch with a filter/no_render still reaches Record the fifth result.
passed_if=$(awk '/^  passed:/ { injob = 1 } injob && /^    runs-on:/ { exit } injob { print }' "$f")
gate_pos=$(printf '%s\n' "$passed_if" | grep -nF "$gate" | head -1 | cut -d: -f1)
batch_pos=$(printf '%s\n' "$passed_if" | grep -nF "needs.plan.outputs.tier == 'batch'" | head -1 | cut -d: -f1)
if [ -n "$gate_pos" ] && [ -n "$batch_pos" ] && [ "$gate_pos" -lt "$batch_pos" ]; then echo "ok: gate precedes batch arm in passed job if"; else echo "FAIL: gate does not precede batch arm (gate=$gate_pos batch=$batch_pos)"; fail=1; fi
# Parentheses in the passed job's if: must balance (an unbalanced expression makes
# the whole run fail to start); scan the block character by character.
paren_status=$(printf '%s\n' "$passed_if" | awk '{
  for (i = 1; i <= length($0); i++) {
    c = substr($0, i, 1)
    if (c == "(") depth++
    else if (c == ")") { depth--; if (depth < 0) { print "unbalanced"; exit } }
  }
} END { if (depth != 0) print "unbalanced"; else print "balanced" }')
if [ "$paren_status" = "balanced" ]; then echo "ok: passed job if parentheses balance"; else echo "FAIL: passed job if parentheses do not balance"; fail=1; fi
check "REGRESSION_FILTER env" grep -qF "REGRESSION_FILTER: \${{ github.event_name == 'workflow_dispatch' && inputs.regression_filter || '' }}" "$f"
check "NO_RENDER env" grep -qF "NO_RENDER: \${{ github.event_name == 'workflow_dispatch' && inputs.no_render && '1' || '0' }}" "$f"
check "RAYLIBGAME_NO_RENDER wiring" grep -qF 'RAYLIBGAME_NO_RENDER="$NO_RENDER"' "$f"
check "--filter wiring" grep -qF 'filter_args=(--filter "$REGRESSION_FILTER")' "$f"
check "shard_args wiring" grep -qF 'shard_args=("--shard" "$SHARD/8")' "$f"
check "args passed to regression.sh" grep -qF '"${shard_args[@]}" "${filter_args[@]}"' "$f"
check "filter description skip/force note" grep -qF 'a filtered dispatch on a commit that already has a run is skipped unless force=true' "$f"
check "filtered summary title" grep -qF 'echo "## Regression --only headless, filter $REGRESSION_FILTER (all, $RAYLIBGAME_VERSION)"' "$f"
check "unfiltered summary title" grep -qF 'echo "## Regression --only headless, shard $SHARD/8 ($SETS, $RAYLIBGAME_VERSION)"' "$f"
check "summary header no_render echo" grep -qF 'echo "no_render: $NO_RENDER"' "$f"
check "summary header regression_filter echo" grep -qF 'echo "regression_filter: ${REGRESSION_FILTER:-<none>}"' "$f"
check "run-step echo" grep -qF 'echo "no_render: $NO_RENDER, regression_filter: ${REGRESSION_FILTER:-<none>}"' "$f"
check "filter sets run_sets default" grep -qF 'run_sets="$SETS"' "$f"
check "filter sets run_sets all" grep -qF 'if [ -n "${REGRESSION_FILTER:-}" ]; then run_sets="all"; fi' "$f"
check "filter sets allow all" grep -qF 'case "$s" in planet|eroded|multiplayer|all)' "$f"
run_sets_count=$(grep -cF 'for s in $run_sets' "$f")
if [ "$run_sets_count" -ge 3 ]; then echo "ok: for s in \$run_sets occurs $run_sets_count times (>= 3)"; else echo "FAIL: for s in \$run_sets occurs $run_sets_count times (< 3)"; fail=1; fi
if grep -q '^  pull_request:' "$f"; then echo "FAIL: pull_request trigger present"; fail=1; else echo "ok: no pull_request trigger"; fi
exit "$fail"
