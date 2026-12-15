#!/usr/bin/env bash
# Fixture tests for run_round.sh driven by a stub bench command; no model.
set -u

SCRIPT="$(cd "$(dirname "$0")/.." && pwd)/run_round.sh"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT

cases=0
fails=0

# Corpus: one G prompt, one T prompt, one Q prompt. The sha256 fields are
# placeholders: run_round does not check them.
for p in g1 t1 q1; do
  printf 'prompt %s\n' "$p" > "$tmp/prompt-$p.txt"
done
{
  printf '{"class":"G","prompt_file":"prompt-g1.txt","sha256":"%s"}\n' \
    "0000000000000000000000000000000000000000000000000000000000000000"
  printf '{"class":"T","prompt_file":"prompt-t1.txt","sha256":"%s"}\n' \
    "1111111111111111111111111111111111111111111111111111111111111111"
  printf '{"class":"Q","prompt_file":"prompt-q1.txt","sha256":"%s"}\n' \
    "2222222222222222222222222222222222222222222222222222222222222222"
} > "$tmp/manifest.jsonl"

# Extra corpora for cases 5 and 6 (sha256 placeholders, unchecked).
printf 'prompt a\n' > "$tmp/prompt-ga.txt"
printf 'prompt b\n' > "$tmp/prompt-gb.txt"
printf '{"class":"G","prompt_file":"prompt-ga.txt","sha256":"0"}\n{"class":"G","prompt_file":"prompt-gb.txt","sha256":"0"}\n' > "$tmp/manifest-g.jsonl"
printf '{"class":"T","prompt_file":"prompt-t1.txt","sha256":"0"}\n{"class":"Q","prompt_file":"prompt-q1.txt","sha256":"0"}\n' > "$tmp/manifest-noG.jsonl"

# Stub bench: one counter file per prompt, so each case can force different
# values out of the repeated G and T calls.
cat > "$tmp/stub-bench.sh" <<'STUB'
#!/usr/bin/env bash
set -u
prompt="$(basename "$1")"
count_file="$STUB_TMP/count-$prompt"
n=0
if [ -f "$count_file" ]; then
  n=$(cat "$count_file")
fi
n=$((n + 1))
printf '%s' "$n" > "$count_file"
case "$prompt" in
  prompt-g1.txt)
    if [ "$n" -lt 3 ]; then
      printf 'out=%s\n' "$STUB_G_OUT1"
    else
      printf 'out=%s\n' "$STUB_G_OUT2"
    fi
    printf 'toks=100\npass=1\n'
    ;;
  prompt-ga.txt)
    if [ "$n" -lt 3 ]; then
      printf 'out=%s\n' "$STUB_GA1"
    else
      printf 'out=%s\n' "$STUB_GA2"
    fi
    printf 'toks=100\npass=1\n'
    ;;
  prompt-gb.txt)
    printf 'out=%s\n' "$STUB_GB"
    printf 'toks=100\npass=1\n'
    ;;
  prompt-t1.txt)
    printf 'toks=%s\n' "$(printf '%s' "$STUB_TOKS_LIST" | awk -v n="$n" '{print $n}')"
    printf 'out=x\npass=1\n'
    ;;
  prompt-q1.txt)
    printf 'pass=%s\n' "$STUB_Q_PASS"
    ;;
esac
STUB
chmod +x "$tmp/stub-bench.sh"

export STUB_TMP="$tmp"

# run CASE sets the stub env vars given as KEY=VALUE args, then runs the round.
run() {
  local kv
  for kv in "$@"; do
    export "${kv?}"
  done
  out="$(RSI_BENCH_CMD="$tmp/stub-bench.sh" bash "$SCRIPT" "${MANIFEST:-$tmp/manifest.jsonl}" "$tmp/out.json" 2>/dev/null)"
  rc=$?
}

# case NAME rc g_identical t_median_toks q_pass: checks rc and the row fields.
case_run() {
  local name="$1" want_rc="$2" want_g="$3" want_toks="$4" want_q="$5"
  cases=$((cases + 1))
  local got_g got_toks got_q
  got_g="$(jq -r '.g_identical' "$tmp/out.json" 2>/dev/null)"
  got_toks="$(jq -r '.t_median_toks' "$tmp/out.json" 2>/dev/null)"
  got_q="$(jq -r '.q_pass' "$tmp/out.json" 2>/dev/null)"
  if [ "$rc" = "$want_rc" ] && [ "$got_g" = "$want_g" ] &&
     [ "$got_toks" = "$want_toks" ] && [ "$got_q" = "$want_q" ]; then
    printf 'ok %s\n' "$name"
  else
    printf 'FAIL %s: got g=%s toks=%s q=%s rc=%s, want g=%s toks=%s q=%s rc=%s\n' \
      "$name" "$got_g" "$got_toks" "$got_q" "$rc" "$want_g" "$want_toks" "$want_q" "$want_rc"
    fails=$((fails + 1))
  fi
}

# identical: the three G runs agree and the T median is the middle value.
rm -f "$tmp"/count-* "$tmp/out.json"
run STUB_G_OUT1=hello STUB_G_OUT2=hello STUB_TOKS_LIST="100 200 300" STUB_Q_PASS=1
case_run identical 0 true 200 1

# differing: the third G run differs, so g_identical is false.
rm -f "$tmp"/count-* "$tmp/out.json"
run STUB_G_OUT1=hello STUB_G_OUT2=world STUB_TOKS_LIST="100 200 300" STUB_Q_PASS=1
case_run differing 0 false 200 1

# q_pass zero: the Q stub reports a failing prompt.
rm -f "$tmp"/count-* "$tmp/out.json"
run STUB_G_OUT1=hello STUB_G_OUT2=hello STUB_TOKS_LIST="100 200 300" STUB_Q_PASS=0
case_run q_pass_zero 0 true 200 0

# no bench command: run_round refuses before touching the manifest.
rm -f "$tmp"/count-* "$tmp/out.json"
out="$(env -u RSI_BENCH_CMD bash "$SCRIPT" "$tmp/manifest.jsonl" "$tmp/out.json" 2>/dev/null)"
rc=$?
cases=$((cases + 1))
if [ "$rc" = "7" ] && [ -z "$out" ]; then
  printf 'ok no-bench-cmd\n'
else
  printf 'FAIL no-bench-cmd: got "%s" rc=%s, want "" rc=7\n' "$out" "$rc"
  fails=$((fails + 1))
fi

# g_mixed: ga differs across its three runs, gb is constant; the later
# identical prompt must not reset the earlier difference.
rm -f "$tmp"/count-* "$tmp/out.json"
export MANIFEST="$tmp/manifest-g.jsonl"
run STUB_GA1=aa STUB_GA2=bb STUB_GB=cc
case_run g_mixed 0 false 0 0
unset MANIFEST

# no-g: the corpus has no G prompt, so g_identical is false.
rm -f "$tmp"/count-* "$tmp/out.json"
export MANIFEST="$tmp/manifest-noG.jsonl"
run STUB_TOKS_LIST="100 200 300" STUB_Q_PASS=1
case_run no-g 0 false 200 1
unset MANIFEST

printf 'test-run-round: %d cases, %d failures\n' "$cases" "$fails"
exit "$fails"
