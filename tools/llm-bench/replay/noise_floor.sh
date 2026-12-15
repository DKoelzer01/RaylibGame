#!/usr/bin/env bash
# RSI replay noise floor: the run-to-run spread of metric T over replay runs on an unchanged
# baseline. gate.sh's rule is "+2% or the noise floor": a run only counts as better when it beats
# the baseline by 2% or by more than the spread measured here, so this script prints the larger of
# the two as the threshold.
# Usage: noise_floor.sh [-n N] <result.json> [<result.json> ...]
# Each file is one compact JSON row of the kind gate.sh reads, carrying "t_median_toks": <number>.
set -u

usage() {
    echo "usage: noise_floor.sh [-n N] <result.json> ..." >&2
    exit 2
}

N=5
n=0                       # plain counter: "${#files[@]}" is an unbound-array error under set -u
files=()
stop=0
while [ $# -gt 0 ]; do
    if [ "$stop" -eq 0 ]; then
        case "$1" in
            --) stop=1; shift; continue ;;
            -n) [ $# -ge 2 ] || usage
                case "$2" in
                    *[!0-9]*|'') usage ;;
                    *) N="$2" ;;
                esac
                shift 2; continue ;;
            -*) usage ;;
        esac
    fi
    files[n]="$1"; n=$((n + 1)); shift     # after "--" a leading - is a file name, not an option
done

[ "$n" -ge 2 ] || { echo "need at least 2 result files" >&2; exit 2; }
[ "$n" -le "$N" ] || n="$N"      # more files than runs asked for: keep the first N only

vals=""
i=0
while [ "$i" -lt "$n" ]; do
    f="${files[i]}"
    [ -f "$f" ] || { echo "missing file: $f" >&2; exit 2; }
    # One compact JSON row per file: take the number that follows the key, drop through its colon.
    v=$(awk 'match($0, /"t_median_toks"[ \t]*:[ \t]*-?[0-9]+(\.[0-9]+)?/) {
                s = substr($0, RSTART, RLENGTH); p = index(s, ":"); print substr(s, p + 1); exit }' "$f")
    [ -n "$v" ] || { echo "missing t_median_toks in $f" >&2; exit 2; }
    vals="$vals $v"
    i=$((i + 1))
done

echo "$vals" | awk '{
    mean = 0
    for (i = 1; i <= NF; ++i) {
        v = $i
        mean += v
        if (i == 1 || v < min) min = v
        if (i == 1 || v > max) max = v
    }
    mean /= NF
    if (mean <= 0) { print "non-positive mean" > "/dev/stderr"; exit 2 }
    spread = (max - min) / mean * 100     # percent of the mean
    printf "noise_floor: %.2f\n", spread
    printf "threshold: %.2f\n", (spread > 2.00 ? spread : 2.00)
}'
