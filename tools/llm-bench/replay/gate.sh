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
# any value is read. noise_floor_pct is optional on the baseline row.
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
fl="$(jq -r '.noise_floor_pct // 0' "$base")"
bq="$(jq -r '.q_pass' "$base")"
cq="$(jq -r '.q_pass' "$cand")"

# Gate 1: the candidate must be the identical build.
if [ "$bg" != "true" ]; then
  echo "rollback"
  echo "reason: candidate g_identical is $bg"
  exit 0
fi

# Gate 2: candidate time must stay within max(2%, floor%) of baseline time.
if ! awk -v c="$ct" -v b="$bt" -v f="$fl" 'BEGIN{m=(f/100>0.02)?f/100:0.02; exit !(c >= b*(1+m))}'; then
  echo "rollback"
  echo "reason: candidate t_median_toks $ct exceeds baseline $bt (floor ${fl}%)"
  exit 0
fi

# Gate 3: candidate quality must not regress.
if ! awk -v c="$cq" -v b="$bq" 'BEGIN{exit !(c >= b)}'; then
  echo "rollback"
  echo "reason: candidate q_pass $cq below baseline $bq"
  exit 0
fi

echo "keep"
echo "reason: identical build within time and quality gates"
exit 0
