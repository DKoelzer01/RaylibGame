#!/usr/bin/env bash
# Cases for noise_floor.sh (tools/llm-bench/replay/noise_floor.sh): what the noise floor and the
# threshold line come out to on an unchanged baseline, and how the argument and input errors read.
# Result rows are written with printf: the tool takes the compact JSON rows gate.sh reads.
SCRIPT="$(cd "$(dirname "$0")/.." && pwd)/noise_floor.sh"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

cases=0
fails=0

# run NAME WANT_OUT WANT_RC -- args...: capture stdout (stderr dropped), compare both in full.
run() {
    name="$1"; want_out="$2"; want_rc="$3"
    shift 3
    [ "$1" = "--" ] && shift
    cases=$((cases + 1))
    out=$(bash "$SCRIPT" "$@" 2>/dev/null)
    rc=$?
    if [ "$out" = "$want_out" ] && [ "$rc" -eq "$want_rc" ]; then
        echo "ok $name"
    else
        fails=$((fails + 1))
        echo "FAIL $name: rc $rc want $want_rc; out '$out' want '$want_out'"
    fi
}

row() { printf '{"t_median_toks":%s}\n' "$1" > "$tmp/$2"; }

# Five identical runs: no spread at all, so the 2% floor stands.
for i in 1 2 3 4 5; do row 100 "ident$i.json"; done
run identical $'noise_floor: 0.00\nthreshold: 2.00' 0 -- "$tmp/ident1.json" "$tmp/ident2.json" \
    "$tmp/ident3.json" "$tmp/ident4.json" "$tmp/ident5.json"

# 97.5..102.5 over a mean of 100: a 5% spread, which is above the 2% floor and becomes the threshold.
row 97.5 s1.json; row 100 s2.json; row 100 s3.json; row 100 s4.json; row 102.5 s5.json
run spread5 $'noise_floor: 5.00\nthreshold: 5.00' 0 -- "$tmp/s1.json" "$tmp/s2.json" "$tmp/s3.json" \
    "$tmp/s4.json" "$tmp/s5.json"

# One file cannot show a spread, and a row without the metric carries none: both are exit 2.
row 100 only.json
run onefile '' 2 -- "$tmp/only.json"
row 100 m1.json; printf '{"t_mean_toks":100}\n' > "$tmp/m2.json"
run missing-metric '' 2 -- "$tmp/m1.json" "$tmp/m2.json"

echo "test-noise-floor: $cases cases, $fails failures"
exit "$fails"
