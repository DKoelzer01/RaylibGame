#!/usr/bin/env bash
# Cases for baseline_row.sh (tools/llm-bench/replay/baseline_row.sh): what the combined row comes out
# to on several identical or varied rounds, how the argument and input errors read, and how the
# generated baseline is consumed by gate.sh.
# Result rows are written with row(): the tool takes the compact JSON rows gate.sh reads.
SCRIPT="$(cd "$(dirname "$0")/.." && pwd)/baseline_row.sh"
GATE="$(cd "$(dirname "$0")/.." && pwd)/gate.sh"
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

row() { printf '{"g_identical":%s,"t_median_toks":%s,"q_pass":%s}\n' "$1" "$2" "$3" > "$tmp/$4"; }

# Five identical rounds: no spread, so the floor stays 0 and the row is ready for gate.sh.
for i in 1 2 3 4 5; do row true 100 2 "ident$i.json"; done
run identical '{"g_identical":true,"t_median_toks":100,"q_pass":2,"noise_floor_pct":0.00}' 0 -- \
    "$tmp/ident1.json" "$tmp/ident2.json" "$tmp/ident3.json" "$tmp/ident4.json" "$tmp/ident5.json"

# An even count averages the two middle values: t 97.5 and 102.5 give 100, q 1 and 3 give 2.
row true 97.5 1 e1.json; row true 102.5 3 e2.json
run even-median '{"g_identical":true,"t_median_toks":100,"q_pass":2,"noise_floor_pct":5.00}' 0 -- \
    "$tmp/e1.json" "$tmp/e2.json"

# An odd count takes the middle value, and any false row makes the combined row disagree.
row true 100 1 o1.json; row false 200 2 o2.json; row true 300 3 o3.json
run odd-median-false '{"g_identical":false,"t_median_toks":200,"q_pass":2,"noise_floor_pct":100.00}' 0 -- \
    "$tmp/o1.json" "$tmp/o2.json" "$tmp/o3.json"

# One file cannot be combined into a baseline row, and a row missing a field is not a valid row.
row true 100 2 only.json
run onefile '' 2 -- "$tmp/only.json"
row true 100 2 g1.json; printf '{"g_identical":true,"t_median_toks":100}\n' > "$tmp/g2.json"
run invalid-row '' 2 -- "$tmp/g1.json" "$tmp/g2.json"

# The generated baseline feeds gate.sh. The two (true,100,2) rows give a median of 100 and a floor of
# 0. t_median_toks is tokens per second: higher is better, and gate.sh keeps a candidate within 2% below
# the baseline or better (#4220). So the candidate at 110 is kept and the candidate at 100 (the baseline
# time) is kept too.
row true 100 2 b1.json; row true 100 2 b2.json
if ! bash "$SCRIPT" "$tmp/b1.json" "$tmp/b2.json" > "$tmp/baseline.json" 2>/dev/null; then
    fails=$((fails + 1))
    echo "FAIL gate-consume: baseline_row.sh failed"
fi
printf '{"g_identical":true,"t_median_toks":110,"q_pass":2}\n' > "$tmp/cand.json"
out=$(bash "$GATE" "$tmp/baseline.json" "$tmp/cand.json" 2>/dev/null | head -1); rc=${PIPESTATUS[0]}
cases=$((cases + 1))
if [ "$out" = "keep" ] && [ "$rc" -eq 0 ]; then echo "ok gate-consume-keep"; else
    fails=$((fails + 1))
    echo "FAIL gate-consume-keep: rc $rc want 0; out '$out' want 'keep'"
fi
printf '{"g_identical":true,"t_median_toks":100,"q_pass":2}\n' > "$tmp/cand.json"
out=$(bash "$GATE" "$tmp/baseline.json" "$tmp/cand.json" 2>/dev/null | head -1); rc=${PIPESTATUS[0]}
cases=$((cases + 1))
if [ "$out" = "keep" ] && [ "$rc" -eq 0 ]; then echo "ok gate-consume-same-keep"; else
    fails=$((fails + 1))
    echo "FAIL gate-consume-same-keep: rc $rc want 0; out '$out' want 'keep'"
fi

printf '{"g_identical":true,"t_median_toks":90,"q_pass":2}\n' > "$tmp/cand.json"
out=$(bash "$GATE" "$tmp/baseline.json" "$tmp/cand.json" 2>/dev/null | head -1); rc=${PIPESTATUS[0]}
cases=$((cases + 1))
if [ "$out" = "rollback" ] && [ "$rc" -eq 0 ]; then echo "ok gate-consume-rollback"; else
    fails=$((fails + 1))
    echo "FAIL gate-consume-rollback: rc $rc want 0; out '$out' want 'rollback'"
fi

echo "test-baseline-row: $cases cases, $fails failures"
exit "$fails"
