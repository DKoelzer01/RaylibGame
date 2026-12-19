#!/usr/bin/env bash
# Build one baseline row from several replay rows. The row carries the agreement flag, the median
# time and quality metrics, and the noise floor from noise_floor.sh so gate.sh can apply the same
# threshold rule to the candidate.
# Usage: baseline_row.sh <round.json> ...
# Each file is one compact JSON row of the kind gate.sh reads, with g_identical, t_median_toks and q_pass.
set -u

usage() {
    echo "usage: baseline_row.sh <round.json> ..." >&2
    exit 2
}

# Fewer than 2 files cannot be combined into a baseline row.
[ "$#" -ge 2 ] || usage

files=("$@")
for f in "${files[@]}"; do
    [ -f "$f" ] || { echo "missing file: $f" >&2; exit 2; }
    # Type-check each row up front: a wrong-typed or missing field exits 2 before any value is read.
    jq -e '(.g_identical|type)=="boolean" and (.t_median_toks|type)=="number" and (.q_pass|type)=="number"' "$f" >/dev/null 2>&1 \
        || { echo "invalid row: $f" >&2; exit 2; }
done

g_identical=$(jq -s 'all(.[]; .g_identical)' "${files[@]}")

# Median over the files' values: collect each one with jq, sort numerically, then take the middle
# value for an odd count or the mean of the two middle values for an even count.
median() {
    for f in "${files[@]}"; do jq -r ".$1" "$f"; done | sort -n | awk '
        { a[NR] = $1 }
        END {
            if (NR % 2) print a[(NR + 1) / 2]
            else print (a[NR / 2] + a[NR / 2 + 1]) / 2
        }
    '
}

# %g keeps a whole median whole (100) and shows a halved one (97.5).
t_median_toks=$(median t_median_toks | awk '{ printf "%g", $1 }')
q_pass=$(median q_pass | awk '{ printf "%g", $1 }')

# The floor is the number noise_floor.sh prints on its first line, kept exactly as printed (two
# decimals). Its stderr stays with ours.
noise_floor_pct=$(bash "$(dirname "$0")/noise_floor.sh" "${files[@]}" \
    | awk '/^noise_floor:/ { print $2; exit }')
[ -n "$noise_floor_pct" ] || { echo "noise_floor.sh produced no floor" >&2; exit 2; }

printf '{"g_identical":%s,"t_median_toks":%s,"q_pass":%s,"noise_floor_pct":%s}\n' \
    "$g_identical" "$t_median_toks" "$q_pass" "$noise_floor_pct"
