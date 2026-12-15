#!/bin/bash
# Fixture test for the RSI replay gate (#4220): feeds gate.sh fixed baseline/candidate rows and
# checks its verdict line and exit code. No GPU, no secrets, no network: everything lives in $tmp.
SCRIPT="$(cd "$(dirname "$0")/.." && pwd)/gate.sh"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
cases=0
fails=0

# baseline_row T Q [F]: F is the noise floor in percent; left out, the gate treats it as 0.
base_row() {
  if [ "$#" -ge 3 ]; then
    jq -n --argjson t "$1" --argjson q "$2" --argjson f "$3" \
      '{t_median_toks:$t,q_pass:$q,noise_floor_pct:$f}' >"$tmp/baseline.json"
  else
    jq -n --argjson t "$1" --argjson q "$2" \
      '{t_median_toks:$t,q_pass:$q}' >"$tmp/baseline.json"
  fi
}

# cand_row G T Q: a candidate is only judged when its run was identical.
cand_row() {
  jq -n --argjson g "$1" --argjson t "$2" --argjson q "$3" \
    '{g_identical:$g,t_median_toks:$t,q_pass:$q}' >"$tmp/candidate.json"
}

# expect NAME WANT_OUT WANT_RC compares the gate's first stdout line and exit code. A rollback's
# exit 1 must not end this script, so the status is taken on the line straight after the command.
expect() {
  local name="$1" want_out="$2" want_rc="$3" got
  out="$(bash "$SCRIPT" "$tmp/baseline.json" "$tmp/candidate.json" 2>/dev/null)"
  rc=$?
  got="$(printf '%s\n' "$out" | sed -n '1p')"
  cases=$((cases + 1))
  if [ "$got" = "$want_out" ] && [ "$rc" = "$want_rc" ]; then
    printf 'ok %s\n' "$name"
  else
    printf 'FAIL %s: want %s/%s, got %s/%s\n' "$name" "$want_out" "$want_rc" "$got" "$rc"
    fails=$((fails + 1))
  fi
}

base_row 100 50
cand_row true 103 52
expect keep-default keep 0

base_row 100 50
cand_row true 101.9 50
expect rollback-t rollback 1

base_row 100 50
cand_row false 200 60
expect rollback-g rollback 1

base_row 100 50 5
cand_row true 105 50
expect keep-floor5 keep 0

base_row 100 50 5
cand_row true 104 50
expect rollback-floor5 rollback 1

base_row 100 50
cand_row true 200 49.9
expect rollback-q rollback 1

base_row 100 50
cand_row true 103 52
rm -f "$tmp/candidate.json"
expect err-missing "" 2

printf '%s' '{oops' >"$tmp/candidate.json"
expect err-json "" 2

base_row 100 50
cand_row true 103 52
out="$(bash "$SCRIPT" "$tmp/baseline.json" "$tmp/candidate.json" 2>/dev/null)"
rc=$?
cases=$((cases + 1))
if [ "$(printf '%s\n' "$out" | sed -n '2p')" != "" ] && \
   case "$(printf '%s\n' "$out" | sed -n '2p')" in reason:*) true;; *) false;; esac; then
  printf 'ok reason-line\n'
else
  printf 'FAIL reason-line: line 2 is not "reason: ..."\n'
  fails=$((fails + 1))
fi

printf 'test-gate: %d cases, %d failures\n' "$cases" "$fails"
exit "$fails"
