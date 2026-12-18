#!/usr/bin/env bash
# RSI replay gate: compare a candidate row against a baseline row and decide
# keep or rollback.
#
# Usage: gate.sh <baseline.json> <candidate.json>
#
# stdout: line 1 is exactly "keep" or "rollback"; line 2 starts with "reason:".
# Exit 0 for keep or rollback, 2 for usage error, missing file, invalid JSON or
# a wrong-typed field.
set -u

if [ "$#" -ne 2 ]; then
  echo "usage: gate.sh <baseline.json> <candidate.json>" >&2
  exit 2
fi

base="$1"
cand="$2"

for f in "$base" "$cand"; do
  if [ ! -f "$f" ]; then
    echo "missing file: $f" >&2
    exit 2
  fi
done

# Validate schema with jq -e type checks so a wrong-typed field exits 2 before
# any value is read. noise_floor_pct is optional on the baseline row (it is
# validated but no longer used by the gates).
if ! jq -e '
  (.g_identical | type) == "boolean"
  and (.t_median_toks | type) == "number"
  and (.q_pass | type) == "number"
' "$cand" >/dev/null 2>&1; then
  echo "invalid candidate row: $cand" >&2
  exit 2
fi

if ! jq -e '
  (.t_median_toks | type) == "number"
  and (.q_pass | type) == "number"
  and ((has("noise_floor_pct") | not) or (.noise_floor_pct | type) == "number")
' "$base" >/dev/null 2>&1; then
  echo "invalid baseline row: $base" >&2
  exit 2
fi

bg="$(jq -r '.g_identical' "$cand")"
bt="$(jq -r '.t_median_toks' "$base")"
ct="$(jq -r '.t_median_toks' "$cand")"
bq="$(jq -r '.q_pass' "$base")"
cq="$(jq -r '.q_pass' "$cand")"

# Gate 1: the candidate must be the identical build.
if [ "$bg" != "true" ]; then
  echo "rollback"
  echo "reason: candidate g_identical is $bg"
  exit 0
fi

# Gate 2: candidate throughput (t_median_toks, higher is better) must be at
# most RSI_T_TOL_PCT percent (default 2) below the baseline, or better. The
# baseline noise floor no longer widens this band.
# Gate 3: candidate q_pass must be no more than RSI_Q_TOL (default 1) below
# the baseline; q_pass is noisy between runs of similar configs.
tp="${RSI_T_TOL_PCT:-2}"
qt="${RSI_Q_TOL:-1}"
for v in "$tp" "$qt"; do
  if ! printf '%s' "$v" | grep -Eq '^[0-9]+([.][0-9]+)?$'; then
    echo "invalid tolerance: $v" >&2
    exit 2
  fi
done

if ! awk -v c="$ct" -v b="$bt" -v p="$tp" 'BEGIN{exit !(c*100 >= b*(100-p))}'; then
  echo "rollback"
  echo "reason: candidate t_median_toks $ct is more than ${tp}% below baseline $bt"
  exit 0
fi

if ! awk -v c="$cq" -v b="$bq" -v t="$qt" 'BEGIN{exit !(c >= b-t)}'; then
  echo "rollback"
  echo "reason: candidate q_pass $cq is more than $qt below baseline $bq"
  exit 0
fi

dt="$(awk -v c="$ct" -v b="$bt" 'BEGIN{printf "%+.2f", (b>0)?(c-b)/b*100:0}')"
dq="$(awk -v c="$cq" -v b="$bq" 'BEGIN{printf "%+g", c-b}')"
echo "keep"
echo "reason: identical build, within time and quality tolerances; T delta ${dt}% Q delta ${dq}"
exit 0
