#!/bin/bash
# RSI replay gate (#4220): decide whether a candidate replay run may keep its change.
# gate.sh <baseline.json> <candidate.json>; stdout line 1 is keep or rollback, line 2 "reason: ...".
# Exit 0 keep, 1 rollback, 2 usage error, missing file, invalid json or a field of the wrong type.
# The runner has jq and awk but no bc: every comparison below is awk over doubles, never bc, and the
# numbers only ever reach awk through -v, never interpolated into the program text.
set -uo pipefail

base="${1:-}"
cand="${2:-}"

# Usage error: exactly two paths.
if [ "$#" -ne 2 ] || [ -z "$base" ] || [ -z "$cand" ]; then
  echo "usage: gate.sh <baseline.json> <candidate.json>" >&2
  exit 2
fi

# Both runs have to be on disk to be compared.
for f in "$base" "$cand"; do
  if [ ! -f "$f" ]; then
    echo "gate.sh: no such file: $f" >&2
    exit 2
  fi
done

# Fail on malformed json rather than reading nothing.
if ! jq -e . "$base" >/dev/null 2>&1; then
  echo "gate.sh: invalid json: $base" >&2
  exit 2
fi
if ! jq -e . "$cand" >/dev/null 2>&1; then
  echo "gate.sh: invalid json: $cand" >&2
  exit 2
fi

# Row schema (flat). -e fails the script when a field is absent or of the wrong type.
if ! jq -e 'type == "object" and
            (.g_identical == true or .g_identical == false) and
            (.t_median_toks | type == "number") and
            (.q_pass | type == "number")' "$cand" >/dev/null 2>&1; then
  echo "gate.sh: candidate row is missing or has the wrong type: g_identical bool, t_median_toks num, q_pass num" >&2
  exit 2
fi
if ! jq -e 'type == "object" and
            (.t_median_toks | type == "number") and
            (.q_pass | type == "number") and
            (if has("noise_floor_pct") then (.noise_floor_pct | type == "number") else true end)' "$base" >/dev/null 2>&1; then
  echo "gate.sh: baseline row is missing or has the wrong type: t_median_toks num, q_pass num, noise_floor_pct num" >&2
  exit 2
fi

cg="$(jq -r '.g_identical' "$cand")"
ct="$(jq -r '.t_median_toks' "$cand")"
cq="$(jq -r '.q_pass' "$cand")"
bt="$(jq -r '.t_median_toks' "$base")"
bq="$(jq -r '.q_pass' "$base")"
# Absent floor means 0 percent.
fl="$(jq -r '.noise_floor_pct // 0' "$base")"

reason=""

# Gate 1: an identical run is the only one that can keep a change.
if [ "$cg" != "true" ]; then
  reason="reason: candidate g_identical is $cg, expected true"
elif ! awk -v c="$ct" -v b="$bt" -v f="$fl" 'BEGIN{m=(f/100>0.02)?f/100:0.02; exit !(c >= b*(1+m))}'; then
  # One threshold: the floor and the 2 percent minimum share a single relative margin.
  reason="reason: median t ${ct} toks below baseline ${bt} toks + max(0.02, ${fl}/100)"
elif ! awk -v c="$cq" -v b="$bq" 'BEGIN{exit !(c >= b)}'; then
  reason="reason: pass q ${cq} below baseline ${bq}"
fi

if [ -n "$reason" ]; then
  echo "rollback"
  echo "$reason"
  exit 1
fi

echo "keep"
echo "reason: identical, t ${ct} toks and q ${cq} within the baseline ${bt} toks / ${bq}"
exit 0
