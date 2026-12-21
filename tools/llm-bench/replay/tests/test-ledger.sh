#!/usr/bin/env bash
set -uo pipefail
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LEDGER="$DIR/../ledger.sh"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
TS="2026-12-15T04:00:00Z"
cases=0
fails=0

row() {
  jq -nc \
    --argjson round "$1" \
    --arg ts "$2" \
    --arg hash "$3" \
    --arg verdict "$4" \
    --arg reason "$5" \
    --argjson t "$6" \
    --argjson q "$7" \
    --argjson g "$8" \
    '{round:$round,ts_utc:$ts,config_hash:$hash,verdict:$verdict,reason:$reason,t_median_toks:$t,q_pass:$q,g_identical:$g}'
}

# 1. ok-append: one valid row -> rc 0, empty stdout/stderr, ledger.jsonl == that row
dir="$tmp/d1"; mkdir -p "$dir"
printf '%s\n' "$(row 1 "$TS" "h1" "keep" "ok" 100 1 true)" >"$tmp/r1.json"
out="$tmp/out1"; err="$tmp/err1"
bash "$LEDGER" append "$dir" "$tmp/r1.json" >"$out" 2>"$err"; rc=$?
printf '%s\n' "$(cat "$tmp/r1.json")" >"$tmp/exp1"
cases=$((cases + 1))
if [ "$rc" -eq 0 ] && cmp -s "$dir/ledger.jsonl" "$tmp/exp1" && [ ! -s "$out" ] && [ ! -s "$err" ]; then
  echo "ok ok-append"
else
  echo "FAIL ok-append: rc=$rc, ledger or streams mismatch"
  [ -f "$dir/ledger.jsonl" ] && echo "  got: $(cat "$dir/ledger.jsonl")"
  [ -s "$out" ] && echo "  stdout: $(cat "$out")"
  [ -s "$err" ] && echo "  stderr: $(cat "$err")"
  fails=$((fails + 1))
fi

# 2. fail-append-verdict: verdict "keep-hold" -> rc 1, exact stderr, no ledger
dir="$tmp/d2"  # deliberately not created: a bad row must not create it
printf '%s\n' "$(row 1 "$TS" "h1" "keep-hold" "ok" 100 1 true)" >"$tmp/r2.json"
out="$tmp/out2"; err="$tmp/err2"
bash "$LEDGER" append "$dir" "$tmp/r2.json" >"$out" 2>"$err"; rc=$?
cases=$((cases + 1))
if [ "$rc" -eq 1 ] && [ "$(cat "$err")" = 'append: bad field verdict: must be "keep" or "rollback"' ] && [ ! -s "$out" ] && [ ! -e "$dir" ]; then
  echo "ok fail-append-verdict"
else
  echo "FAIL fail-append-verdict: rc=$rc, stderr='$(cat "$err")'"
  fails=$((fails + 1))
fi

# 3. ok-append-only: two appends, existing row never rewritten
dir="$tmp/d3"; mkdir -p "$dir"
rowA="$(row 1 "$TS" "h1" "keep" "ok" 100 1 true)"
rowB="$(row 2 "$TS" "h2" "rollback" "fail" 200 0 false)"
printf '%s\n' "$rowA" >"$tmp/rA.json"
printf '%s\n' "$rowB" >"$tmp/rB.json"
out="$tmp/out3"; err="$tmp/err3"
bash "$LEDGER" append "$dir" "$tmp/rA.json" >"$out" 2>"$err"; rcA=$?
bash "$LEDGER" append "$dir" "$tmp/rB.json" >"$out" 2>"$err"; rcB=$?
{ printf '%s\n' "$rowA"; printf '%s\n' "$rowB"; } >"$tmp/exp3"
cases=$((cases + 1))
if [ "$rcA" -eq 0 ] && [ "$rcB" -eq 0 ] && cmp -s "$dir/ledger.jsonl" "$tmp/exp3" && [ ! -s "$out" ] && [ ! -s "$err" ]; then
  echo "ok ok-append-only"
else
  echo "FAIL ok-append-only: rc=$rcA/$rcB, ledger or streams mismatch"
  fails=$((fails + 1))
fi

# 4. fail-append-control: newline in reason -> rc 1, exact stderr, no ledger
dir="$tmp/d4"; mkdir -p "$dir"
reason=$'a\nb'
printf '%s\n' "$(row 1 "$TS" "h1" "keep" "$reason" 100 1 true)" >"$tmp/r4.json"
out="$tmp/out4"; err="$tmp/err4"
bash "$LEDGER" append "$dir" "$tmp/r4.json" >"$out" 2>"$err"; rc=$?
cases=$((cases + 1))
if [ "$rc" -eq 1 ] && [ "$(cat "$err")" = 'append: bad field reason: control character' ] && [ ! -s "$out" ] && [ ! -f "$dir/ledger.jsonl" ]; then
  echo "ok fail-append-control"
else
  echo "FAIL fail-append-control: rc=$rc, stderr='$(cat "$err")'"
  fails=$((fails + 1))
fi

# 5. ok-caps-rounds: 19 seeds -> "ok", 20th -> "stop-rounds"
dir="$tmp/d5"; mkdir -p "$dir"
for i in {1..19}; do
  printf '%s\n' "$(row "$i" "$TS" "h$i" "keep" "ok" 100 1 true)" >"$tmp/r5_$i.json"
  bash "$LEDGER" append "$dir" "$tmp/r5_$i.json" >"$tmp/out5" 2>"$tmp/err5"
done
out="$tmp/out5"; err="$tmp/err5"
start=$(date -u -d "@$(($(date +%s) - 14400))" +%Y-%m-%dT%H:%M:%SZ)
bash "$LEDGER" caps "$dir" 20 6 "$start" >"$out" 2>"$err"; rc=$?
cp "$out" "$tmp/out5a"; cp "$err" "$tmp/err5a"
printf '%s\n' "$(row 20 "$TS" "h20" "keep" "ok" 100 1 true)" >"$tmp/r5_20.json"
bash "$LEDGER" append "$dir" "$tmp/r5_20.json" >"$tmp/out5b" 2>"$tmp/err5b"
bash "$LEDGER" caps "$dir" 20 6 "$start" >"$out" 2>"$err"; rc2=$?
cases=$((cases + 1))
if [ "$rc" -eq 0 ] && [ "$(cat "$tmp/out5a")" = "ok" ] && [ ! -s "$tmp/err5a" ] && \
   [ "$rc2" -eq 0 ] && [ "$(cat "$out")" = "stop-rounds" ] && [ ! -s "$err" ]; then
  echo "ok ok-caps-rounds"
else
  echo "FAIL ok-caps-rounds: rc=$rc/$rc2, out='$(cat "$tmp/out5a")'/'$(cat "$out")'"
  [ -s "$tmp/err5a" ] && echo "  err5a: $(cat "$tmp/err5a")"
  [ -s "$err" ] && echo "  err: $(cat "$err")"
  fails=$((fails + 1))
fi

# 6. ok-caps-hours: start 4h ago -> "ok", start 8h ago -> "stop-hours"
dir="$tmp/d6"; mkdir -p "$dir"
printf '%s\n' "$(row 1 "$TS" "h1" "keep" "ok" 100 1 true)" >"$tmp/r6.json"
bash "$LEDGER" append "$dir" "$tmp/r6.json" >"$tmp/out6" 2>"$tmp/err6"
start4=$(date -u -d "@$(($(date +%s) - 14400))" +%Y-%m-%dT%H:%M:%SZ)
start8=$(date -u -d "@$(($(date +%s) - 28800))" +%Y-%m-%dT%H:%M:%SZ)
bash "$LEDGER" caps "$dir" 20 6 "$start4" >"$tmp/out6a" 2>"$tmp/err6a"; rc4=$?
bash "$LEDGER" caps "$dir" 20 6 "$start8" >"$tmp/out6b" 2>"$tmp/err6b"; rc8=$?
cases=$((cases + 1))
if [ "$rc4" -eq 0 ] && [ "$(cat "$tmp/out6a")" = "ok" ] && [ ! -s "$tmp/err6a" ] && \
   [ "$rc8" -eq 0 ] && [ "$(cat "$tmp/out6b")" = "stop-hours" ] && [ ! -s "$tmp/err6b" ]; then
  echo "ok ok-caps-hours"
else
  echo "FAIL ok-caps-hours: rc=$rc4/$rc8, out='$(cat "$tmp/out6a")'/'$(cat "$tmp/out6b")'"
  fails=$((fails + 1))
fi

# 7. ok-summary: three rows -> summary line; best is the keep with the highest T (aaa, 120)
dir="$tmp/d7"; mkdir -p "$dir"
printf '%s\n' "$(row 1 "$TS" "aaa" "keep" "ok" 120 1 true)" >"$tmp/r7a.json"
printf '%s\n' "$(row 2 "$TS" "bbb" "keep" "ok" 100 1 true)" >"$tmp/r7b.json"
printf '%s\n' "$(row 3 "$TS" "ccc" "rollback" "fail" 90 0 false)" >"$tmp/r7c.json"
bash "$LEDGER" append "$dir" "$tmp/r7a.json" >"$tmp/out7" 2>"$tmp/err7"
bash "$LEDGER" append "$dir" "$tmp/r7b.json" >"$tmp/out7" 2>"$tmp/err7"
bash "$LEDGER" append "$dir" "$tmp/r7c.json" >"$tmp/out7" 2>"$tmp/err7"
out="$tmp/out7"; err="$tmp/err7"
bash "$LEDGER" summary "$dir" >"$out" 2>"$err"; rc=$?
cases=$((cases + 1))
if [ "$rc" -eq 0 ] && [ "$(cat "$out")" = 'rounds=3 keeps=2 rollbacks=1 best=aaa' ] && [ ! -s "$err" ]; then
  echo "ok ok-summary"
else
  echo "FAIL ok-summary: rc=$rc, output='$(cat "$out")'"
  [ -s "$err" ] && echo "  stderr: $(cat "$err")"
  fails=$((fails + 1))
fi

# 8. ok-summary-empty: no ledger.jsonl -> empty summary
dir="$tmp/d8"; mkdir -p "$dir"
out="$tmp/out8"; err="$tmp/err8"
bash "$LEDGER" summary "$dir" >"$out" 2>"$err"; rc=$?
cases=$((cases + 1))
if [ "$rc" -eq 0 ] && [ "$(cat "$out")" = "rounds=0 keeps=0 rollbacks=0 best=-" ] && [ ! -s "$err" ]; then
  echo "ok ok-summary-empty"
else
  echo "FAIL ok-summary-empty: rc=$rc, output='$(cat "$out")'"
  [ -s "$err" ] && echo "  stderr: $(cat "$err")"
  fails=$((fails + 1))
fi

# 9. run-id: with RSI_RUN_ID set, a fresh id starts at round count 0 and summary counts only that run
dir="$tmp/d9"; mkdir -p "$dir"
printf '%s\n' "$(row 1 "$TS" "old1" "keep" "ok" 300 1 true)" >"$tmp/r9a.json"
printf '%s\n' "$(row 1 "$TS" "new1" "keep" "ok" 100 1 true)" >"$tmp/r9b.json"
RSI_RUN_ID=run-a bash "$LEDGER" append "$dir" "$tmp/r9a.json" >/dev/null 2>&1
RSI_RUN_ID=run-b bash "$LEDGER" append "$dir" "$tmp/r9b.json" >/dev/null 2>&1
sa="$(RSI_RUN_ID=run-a bash "$LEDGER" summary "$dir" 2>/dev/null)"
sb="$(RSI_RUN_ID=run-b bash "$LEDGER" summary "$dir" 2>/dev/null)"
sc="$(RSI_RUN_ID=run-c bash "$LEDGER" summary "$dir" 2>/dev/null)"
sall="$(bash "$LEDGER" summary "$dir" 2>/dev/null)"
cases=$((cases + 1))
if [ "$sa" = 'rounds=1 keeps=1 rollbacks=0 best=old1' ] && [ "$sb" = 'rounds=1 keeps=1 rollbacks=0 best=new1' ] \
  && [ "$sc" = 'rounds=0 keeps=0 rollbacks=0 best=-' ] && [ "$sall" = 'rounds=2 keeps=2 rollbacks=0 best=old1' ]; then
  echo "ok run-id-reset"
else
  echo "FAIL run-id-reset: a='$sa' b='$sb' c='$sc' all='$sall'"
  fails=$((fails + 1))
fi

printf 'test-ledger: %d cases, %d failures\n' "$cases" "$fails"
exit "$fails"
