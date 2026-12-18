#!/usr/bin/env bash
# Fixture tests for gate.sh: each case drives the gate with two JSON rows and
# checks the verdict line plus the exit code.
set -u

SCRIPT="$(cd "$(dirname "$0")/.." && pwd)/gate.sh"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT

cases=0
fails=0

# base_row T Q [F] -> {"t_median_toks":T,"q_pass":Q}, plus noise_floor_pct:F only
# when F is given.
base_row() {
  if [ "$#" -ge 3 ]; then
    printf '%s' "{\"t_median_toks\":$1,\"q_pass\":$2,\"noise_floor_pct\":$3}" > "$tmp/baseline.json"
  else
    printf '%s' "{\"t_median_toks\":$1,\"q_pass\":$2}" > "$tmp/baseline.json"
  fi
}

# cand_row G T Q -> {"g_identical":G,"t_median_toks":T,"q_pass":Q}
cand_row() {
  printf '%s' "{\"g_identical\":$1,\"t_median_toks\":$2,\"q_pass\":$3}" > "$tmp/candidate.json"
}

run() {
  out="$(bash "$SCRIPT" "$tmp/baseline.json" "$tmp/candidate.json" 2>/dev/null)"
  rc=$?
}

# expect NAME WANT_OUT WANT_RC compares the first line of out and rc.
expect() {
  cases=$((cases + 1))
  local name="$1" want_out="$2" want_rc="$3"
  local got_out
  got_out="$(printf '%s' "$out" | awk 'NR==1')"
  if [ "$got_out" = "$want_out" ] && [ "$rc" = "$want_rc" ]; then
    printf 'ok %s\n' "$name"
  else
    printf 'FAIL %s: got "%s" rc=%s, want "%s" rc=%s\n' "$name" "$got_out" "$rc" "$want_out" "$want_rc"
    fails=$((fails + 1))
  fi
}

base_row 100 50
cand_row true 103 52
run
expect keep-default keep 0

# T band: 2% below baseline is kept, just past it rolls back (#4220 boundary).
base_row 100 50
cand_row true 98 50
run
expect keep-t-boundary keep 0

base_row 100 50
cand_row true 97.9 50
run
expect rollback-t rollback 0

base_row 100 50
cand_row false 200 60
run
expect rollback-g rollback 0

# The noise floor no longer widens or narrows the band.
base_row 100 50 9
cand_row true 98 50
run
expect keep-floor-ignored keep 0

base_row 100 50 9
cand_row true 97 50
run
expect rollback-floor-ignored rollback 0

# Q tolerance: one below is kept, two below rolls back.
base_row 100 50
cand_row true 100 49
run
expect keep-q-minus1 keep 0

base_row 100 50
cand_row true 200 48
run
expect rollback-q rollback 0

base_row 100 50
cand_row true 103 52
rm -f "$tmp/candidate.json"
run
expect err-missing '' 2

base_row 100 50
printf '%s' '{oops' > "$tmp/candidate.json"
run
expect err-json '' 2

base_row 100 50
cand_row true 103 52
run
# Case 9 reruns case 1: verdict plus the reason line on stdout.
expect reason-line keep 0
cases=$((cases + 1))
second="$(printf '%s' "$out" | awk 'NR==2')"
if [ "${second#reason:}" != "$second" ]; then
  printf 'ok reason-line\n'
else
  printf 'FAIL reason-line: second line "%s" does not start with "reason:"\n' "$second"
  fails=$((fails + 1))
fi

base_row 100 50
cand_row true 102 50
run
expect keep-boundary keep 0

# Env overrides.
base_row 100 50
cand_row true 95 50
RSI_T_TOL_PCT=5 run
expect keep-env-t keep 0
base_row 100 50
cand_row true 100 48
RSI_Q_TOL=2 run
expect keep-env-q keep 0
base_row 100 50
cand_row true 100 50
RSI_T_TOL_PCT=abc run
expect err-env '' 2

# Keep reason reports the deltas.
base_row 100 50
cand_row true 105 51
run
cases=$((cases + 1))
if printf '%s' "$out" | awk 'NR==2' | grep -q 'T delta +5.00% Q delta +1'; then printf 'ok keep-delta-line\n'; else printf 'FAIL keep-delta-line: %s\n' "$out"; fails=$((fails + 1)); fi

# Run 7 of loop A (#4220): baseline T 274.15, Q 7. Q tolerance is 1, T tolerance 2%.
base_row 274.15 7
cand_row true 273.6 7
run
expect run7-r1-keep keep 0
cand_row true 275.8 6
run
expect run7-r3-keep keep 0
cand_row true 280.0 6
run
expect run7-r4-keep keep 0
cand_row true 280.0 5
run
expect run7-r2-rollback-q rollback 0
cand_row true 265.9 7
run
expect run7-t-minus3-rollback rollback 0
# Exactly -2% keeps: the gate is c*100 >= b*(100-p).
base_row 100 7
cand_row true 98 7
run
expect t-exactly-minus2-keep keep 0

printf 'test-gate: %d cases, %d failures\n' "$cases" "$fails"
exit "$fails"
