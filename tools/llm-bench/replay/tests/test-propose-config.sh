#!/usr/bin/env bash
# Fixture tests for propose_config.sh: each case drives the proposer through
# multiple rounds and checks the candidate config, state files, and exit code.
set -u

SCRIPT="$(cd "$(dirname "$0")/.." && pwd)/propose_config.sh"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT

cases=0
fails=0

# Fresh state directory
fresh_state() {
  rm -rf "$tmp/state"
  mkdir -p "$tmp/state"
}

# Write fixtures
setup_fixtures() {
  printf '%s\n' '{"knob":"threads","type":"int","values":[8,16],"gate":"none"}' > "$tmp/allowlist.jsonl"
  printf '%s\n' '{"knob":"batch","type":"int","values":[512],"gate":"none"}' >> "$tmp/allowlist.jsonl"
  printf '%s\n' '{"knob":"experts","type":"int","values":[8],"gate":"user"}' >> "$tmp/allowlist.jsonl"
  printf '%s' '{"threads":4,"batch":256}' > "$tmp/current.json"
}

# run <state-dir> <round>: invoke the script and capture output, rc, stderr
run() {
  out="$(bash "$SCRIPT" "$tmp/allowlist.jsonl" "$tmp/current.json" "$1" "$2" 2>"$tmp/err")"
  rc=$?
}

setup_fixtures

# ok-first-pick: round 1 picks first value of first knob
fresh_state
run "$tmp/state" 1
cases=$((cases + 1))
want_out='{"threads":8,"batch":256}'
want_rc=0
want_cand='{"threads":8,"batch":256}'
want_proposals='{"round":1,"knob":"threads","old":4,"new":8}'
want_tried='{"round":1,"knob":"threads","old":4,"new":8}'
want_err=''
got_out="$out"
got_rc="$rc"
got_cand="$(cat "$tmp/state/candidate.json" 2>/dev/null || echo '')"
got_proposals="$(cat "$tmp/state/proposals.jsonl" 2>/dev/null || echo '')"
got_tried="$(cat "$tmp/state/tried.jsonl" 2>/dev/null || echo '')"
got_err="$(cat "$tmp/err" 2>/dev/null || echo '')"
if [ "$got_out" = "$want_out" ] && [ "$got_rc" = "$want_rc" ] && \
   [ "$got_cand" = "$want_cand" ] && [ "$got_proposals" = "$want_proposals" ] && \
   [ "$got_tried" = "$want_tried" ] && [ "$got_err" = "$want_err" ]; then
  printf 'ok ok-first-pick\n'
else
  printf 'FAIL ok-first-pick: got out="%s" rc=%s cand="%s" proposals="%s" tried="%s" err="%s", want out="%s" rc=%s cand="%s" proposals="%s" tried="%s" err="%s"\n' \
    "$got_out" "$got_rc" "$got_cand" "$got_proposals" "$got_tried" "$got_err" \
    "$want_out" "$want_rc" "$want_cand" "$want_proposals" "$want_tried" "$want_err"
  fails=$((fails + 1))
fi

# ok-skip-tried: rounds 1 then 2, round 2 picks second value
fresh_state
run "$tmp/state" 1
run "$tmp/state" 2
cases=$((cases + 1))
want_out='{"threads":16,"batch":256}'
want_rc=0
want_tried='{"round":1,"knob":"threads","old":4,"new":8}
{"round":2,"knob":"threads","old":4,"new":16}'
got_out="$out"
got_rc="$rc"
got_tried="$(cat "$tmp/state/tried.jsonl" 2>/dev/null || echo '')"
got_err="$(cat "$tmp/err" 2>/dev/null || echo '')"
if [ "$got_out" = "$want_out" ] && [ "$got_rc" = "$want_rc" ] && \
   [ "$got_tried" = "$want_tried" ] && [ "$got_err" = "$want_err" ]; then
  printf 'ok ok-skip-tried\n'
else
  printf 'FAIL ok-skip-tried: got out="%s" rc=%s tried="%s" err="%s", want out="%s" rc=%s tried="%s" err="%s"\n' \
    "$got_out" "$got_rc" "$got_tried" "$got_err" \
    "$want_out" "$want_rc" "$want_tried" "$want_err"
  fails=$((fails + 1))
fi

# ok-keep-order: rounds 1-3, round 3 exhausts threads and moves to batch
fresh_state
run "$tmp/state" 1
run "$tmp/state" 2
run "$tmp/state" 3
cases=$((cases + 1))
want_out='{"threads":4,"batch":512}'
want_rc=0
got_out="$out"
got_rc="$rc"
got_err="$(cat "$tmp/err" 2>/dev/null || echo '')"
# Check "experts" appears nowhere in state files
if echo "$(cat "$tmp/state"/* 2>/dev/null || echo '')" | grep -q "experts"; then
  got_experts_found=1
else
  got_experts_found=0
fi
want_experts_found=0
if [ "$got_out" = "$want_out" ] && [ "$got_rc" = "$want_rc" ] && \
   [ "$got_err" = "$want_err" ] && [ "$got_experts_found" = "$want_experts_found" ]; then
  printf 'ok ok-keep-order\n'
else
  printf 'FAIL ok-keep-order: got out="%s" rc=%s err="%s" experts_found=%s, want out="%s" rc=%s err="%s" experts_found=%s\n' \
    "$got_out" "$got_rc" "$got_err" "$got_experts_found" \
    "$want_out" "$want_rc" "$want_err" "$want_experts_found"
  fails=$((fails + 1))
fi

# fail-exhausted: rounds 1-3 succeed, round 4 exhausts space
fresh_state
run "$tmp/state" 1
rc1="$rc"
run "$tmp/state" 2
rc2="$rc"
run "$tmp/state" 3
rc3="$rc"
run "$tmp/state" 4
cases=$((cases + 1))
want_rc=3
want_out=''
want_err='space exhausted'
want_proposals='{"round":1,"knob":"threads","old":4,"new":8}
{"round":2,"knob":"threads","old":4,"new":16}
{"round":3,"knob":"batch","old":256,"new":512}'
want_cand='{"threads":4,"batch":512}'
got_out="$out"
got_rc="$rc"
got_err="$(cat "$tmp/err" 2>/dev/null || echo '')"
got_proposals="$(cat "$tmp/state/proposals.jsonl" 2>/dev/null || echo '')"
got_cand="$(cat "$tmp/state/candidate.json" 2>/dev/null || echo '')"
if [ "$got_rc" = "$want_rc" ] && [ "$got_out" = "$want_out" ] && \
   [ "$got_err" = "$want_err" ] && [ "$got_proposals" = "$want_proposals" ] && \
   [ "$got_cand" = "$want_cand" ]; then
  printf 'ok fail-exhausted\n'
else
  printf 'FAIL fail-exhausted: got rc=%s out="%s" err="%s" proposals="%s" cand="%s", want rc=%s out="%s" err="%s" proposals="%s" cand="%s"\n' \
    "$got_rc" "$got_out" "$got_err" "$got_proposals" "$got_cand" \
    "$want_rc" "$want_out" "$want_err" "$want_proposals" "$want_cand"
  fails=$((fails + 1))
fi

# fail-bad-current: current.json is invalid JSON array
fresh_state
printf '%s' '[1,2]' > "$tmp/current.json"
run "$tmp/state" 1
cases=$((cases + 1))
want_rc=1
want_out=''
want_err="invalid current config: $tmp/current.json"
got_out="$out"
got_rc="$rc"
got_err="$(cat "$tmp/err" 2>/dev/null || echo '')"
if [ "$got_rc" = "$want_rc" ] && [ "$got_out" = "$want_out" ] && [ "$got_err" = "$want_err" ]; then
  printf 'ok fail-bad-current\n'
else
  printf 'FAIL fail-bad-current: got rc=%s out="%s" err="%s", want rc=%s out="%s" err="%s"\n' \
    "$got_rc" "$got_out" "$got_err" "$want_rc" "$want_out" "$want_err"
  fails=$((fails + 1))
fi
# Restore current.json
printf '%s' '{"threads":4,"batch":256}' > "$tmp/current.json"

# fail-bad-tried: after round 1, append malformed line to tried.jsonl
fresh_state
run "$tmp/state" 1
printf '%s\n' 'not-json' >> "$tmp/state/tried.jsonl"
run "$tmp/state" 2
cases=$((cases + 1))
want_rc=2
want_out=''
want_err='invalid tried.jsonl line: 2'
want_proposals='{"round":1,"knob":"threads","old":4,"new":8}'
got_out="$out"
got_rc="$rc"
got_err="$(cat "$tmp/err" 2>/dev/null || echo '')"
got_proposals="$(cat "$tmp/state/proposals.jsonl" 2>/dev/null || echo '')"
if [ "$got_rc" = "$want_rc" ] && [ "$got_out" = "$want_out" ] && \
   [ "$got_err" = "$want_err" ] && [ "$got_proposals" = "$want_proposals" ]; then
  printf 'ok fail-bad-tried\n'
else
  printf 'FAIL fail-bad-tried: got rc=%s out="%s" err="%s" proposals="%s", want rc=%s out="%s" err="%s" proposals="%s"\n' \
    "$got_rc" "$got_out" "$got_err" "$got_proposals" \
    "$want_rc" "$want_out" "$want_err" "$want_proposals"
  fails=$((fails + 1))
fi

# fail-ctrl-knob: allowlist with control character in knob name
fresh_state
printf '%s\n' '{"knob":"th\u0001reads","type":"int","values":[8],"gate":"none"}' > "$tmp/allowlist2.jsonl"
out="$(bash "$SCRIPT" "$tmp/allowlist2.jsonl" "$tmp/current.json" "$tmp/state" 1 2>"$tmp/err")"
rc=$?
cases=$((cases + 1))
want_rc=1
want_out=''
want_err='invalid allowlist line: 1'
got_out="$out"
got_rc="$rc"
got_err="$(cat "$tmp/err" 2>/dev/null || echo '')"
if [ "$got_rc" = "$want_rc" ] && [ "$got_out" = "$want_out" ] && [ "$got_err" = "$want_err" ]; then
  printf 'ok fail-ctrl-knob\n'
else
  printf 'FAIL fail-ctrl-knob: got rc=%s out="%s" err="%s", want rc=%s out="%s" err="%s"\n' \
    "$got_rc" "$got_out" "$got_err" "$want_rc" "$want_out" "$want_err"
  fails=$((fails + 1))
fi

printf 'test-propose-config: %d cases, %d failures\n' "$cases" "$fails"
exit "$fails"
