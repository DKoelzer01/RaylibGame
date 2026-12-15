#!/usr/bin/env bash
set -u

HERE="$(cd "$(dirname "$0")" && pwd)"
if [ ! -f "$HERE/../loop_a.sh" ]; then
  echo "missing $HERE/../loop_a.sh" >&2
  exit 1
fi

tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
ok=0
fail=0

assert_rc() {
  local name="$1" expected="$2" actual="$3"
  if [ "$actual" -eq "$expected" ]; then
    ok=$((ok + 1))
  else
    fail=$((fail + 1))
    echo "$name: expected rc $expected, got $actual" >&2
  fi
}

assert_file_equal() {
  local name="$1" expected="$2" actual="$3"
  if [ "$expected" = "$actual" ]; then
    ok=$((ok + 1))
  else
    fail=$((fail + 1))
    echo "$name: expected [$expected], got [$actual]" >&2
  fi
}

assert_contains() {
  local name="$1" text="$2" expected="$3"
  if [ "${text#*"$expected"}" != "$text" ]; then
    ok=$((ok + 1))
  else
    fail=$((fail + 1))
    echo "$name: missing [$expected]" >&2
  fi
}

mkfixture() {
  local d="$1"
  mkdir -p "$d/bin"

  printf '%s\n' '{"knob":"batch","type":"int","values":[256,512],"gate":"none"}' > "$d/allowlist.jsonl"
  printf '%s\n' '{"t_median_toks":100,"q_pass":1}' > "$d/baseline.json"
  : > "$d/p1.txt"
  printf '%s\n%s\n%s\n' \
    '{"class":"T","prompt_file":"p1.txt"}' \
    '{"class":"Q","prompt_file":"p1.txt"}' \
    '{"class":"G","prompt_file":"p1.txt"}' > "$d/manifest.jsonl"

  cat > "$d/bin/config_space.sh" <<'EOF'
#!/usr/bin/env bash
printf 'OK 1 knobs\n'
exit 0
EOF

  cat > "$d/bin/propose.sh" <<'EOF'
#!/usr/bin/env bash
set -u
allowlist="$1"
current="$2"
state_dir="$3"
round="$4"
if [ "$round" -gt "${STUB_PROPOSE_N:-99}" ]; then
  exit 3
fi
jq -cn --argjson v "$((255 + round))" '{batch:$v}' > "$state_dir/candidate.json"
printf '%s\n' "$state_dir/candidate.json" >> "$state_dir/tried.jsonl"
printf '%s\n' "$(cat "$state_dir/candidate.json")"
exit 0
EOF

  cat > "$d/bin/ledger.sh" <<'EOF'
#!/usr/bin/env bash
set -u
sub="$1"
case "$sub" in
  caps)
    state_dir="$2"
    max="$3"
    if [ -f "$state_dir/ledger.jsonl" ] && [ "$(wc -l < "$state_dir/ledger.jsonl")" -ge "$max" ]; then
      echo "stop-rounds"
    else
      echo "ok"
    fi
    ;;
  append)
    state_dir="$2"
    row="$3"
    cat "$row" >> "$state_dir/ledger.jsonl"
    ;;
  summary)
    state_dir="$2"
    ledger="$state_dir/ledger.jsonl"
    if [ -f "$ledger" ]; then
      rounds="$(wc -l < "$ledger")"
      keeps="$(jq -s '[.[] | select(.verdict == "keep")] | length' "$ledger")"
      rollbacks="$(jq -s '[.[] | select(.verdict == "rollback")] | length' "$ledger")"
    else
      rounds=0
      keeps=0
      rollbacks=0
    fi
    printf 'rounds=%s keeps=%s rollbacks=%s\n' "$rounds" "$keeps" "$rollbacks"
    ;;
esac
exit 0
EOF

  cat > "$d/bin/apply.sh" <<'EOF'
#!/usr/bin/env bash
set -u
candidate="$1"
printf 'apply\n' >> "$STUB_APPLY_LOG"
if [ "${STUB_APPLY_FAIL:-no}" = "yes" ]; then
  exit 1
fi
cp "$candidate" "$STUB_LIVE"
exit 0
EOF

  cat > "$d/bin/restore.sh" <<'EOF'
#!/usr/bin/env bash
set -u
snapshot="$1"
cp "$snapshot" "$STUB_LIVE"
printf 'restore %s\n' "$(basename "$snapshot")" >> "$STUB_RESTORE_LOG"
exit 0
EOF

  cat > "$d/bin/bench.sh" <<'EOF'
#!/usr/bin/env bash
set -u
if [ -n "${STUB_BENCH_RAN:-}" ]; then
  touch "$STUB_BENCH_RAN"
fi
if [ "${STUB_KILL:-no}" = "yes" ]; then
  kill -TERM "$RSI_LOOP_A_PID" 2>/dev/null || true
fi
printf 'toks=%s\npass=1\nout=hi\n' "${STUB_TOKS:-110}"
exit 0
EOF

  chmod +x "$d"/bin/*
  printf '{}\n' > "$d/live.json"
}

env_no_signed() {
  d="$1"
  printf '%s %s %s %s %s %s %s %s %s %s %s %s %s %s\n' \
    "RSI_ALLOWLIST=$d/allowlist.jsonl" \
    "RSI_MANIFEST=$d/manifest.jsonl" \
    "RSI_BASELINE=$d/baseline.json" \
    "RSI_STATE=$d/state" \
    "RSI_APPLY_CMD=$d/bin/apply.sh" \
    "RSI_RESTORE_CMD=$d/bin/restore.sh" \
    "RSI_BENCH_CMD=$d/bin/bench.sh" \
    "RSI_CONFIG_SPACE=$d/bin/config_space.sh" \
    "RSI_PROPOSE=$d/bin/propose.sh" \
    "RSI_LEDGER=$d/bin/ledger.sh" \
    "STUB_LIVE=$d/live.json" \
    "STUB_APPLY_LOG=$d/apply.log" \
    "STUB_RESTORE_LOG=$d/restore.log"
}

run_raw() {
  d="$1"; shift
  timeout 60 env "${@:1:$#-1}" bash "$HERE/../loop_a.sh" > "$d/out.txt" 2> "$d/err.txt"
  rc=$?
}

run_fixture() {
  local fixture_dir="$1"
  shift
  run_raw "$fixture_dir" $(env_no_signed "$fixture_dir") "$@" "$fixture_dir"
}

case1_fail_unsigned() {
  local d="$tmp/case1"
  mkfixture "$d"

  run_fixture "$d" RSI_STATE="$d/state-x"
  assert_rc "case1 unsigned rc" 8 "$rc"
  local err
  err="$(cat "$d/err.txt")"
  assert_contains "case1 unsigned stderr" "$err" "allowlist not signed off"
  if [ ! -e "$d/state-x" ]; then ok=$((ok + 1)); else fail=$((fail + 1)); echo "case1 unsigned created state-x" >&2; fi

  run_fixture "$d" RSI_ALLOWLIST_SIGNED=no RSI_STATE="$d/state-x"
  assert_rc "case1 no rc" 8 "$rc"
  err="$(cat "$d/err.txt")"
  assert_contains "case1 no stderr" "$err" "allowlist not signed off"
  if [ ! -e "$d/state-x" ]; then ok=$((ok + 1)); else fail=$((fail + 1)); echo "case1 no created state-x" >&2; fi
}

case2_fail_apply_unset() {
  local d="$tmp/case2"
  mkfixture "$d"

  run_fixture "$d" RSI_ALLOWLIST_SIGNED=yes RSI_APPLY_CMD=
  assert_rc "case2 apply unset rc" 7 "$rc"
  local err
  err="$(cat "$d/err.txt")"
  assert_contains "case2 apply stderr" "$err" "RSI_APPLY_CMD"
  if [ ! -e "$d/state" ]; then ok=$((ok + 1)); else fail=$((fail + 1)); echo "case2 apply created state" >&2; fi

  run_fixture "$d" RSI_ALLOWLIST_SIGNED=yes RSI_RESTORE_CMD=
  assert_rc "case2 restore unset rc" 7 "$rc"
  err="$(cat "$d/err.txt")"
  assert_contains "case2 restore stderr" "$err" "RSI_RESTORE_CMD"
  if [ ! -e "$d/state" ]; then ok=$((ok + 1)); else fail=$((fail + 1)); echo "case2 restore created state" >&2; fi
}

case3_ok_keep() {
  local d="$tmp/case3"
  mkfixture "$d"

  run_fixture "$d" RSI_ALLOWLIST_SIGNED=yes STUB_TOKS=110 RSI_MAX_ROUNDS=1
  assert_rc "case3 rc" 0 "$rc"

  local lines verdict live_batch current_batch last_line
  lines="$(wc -l < "$d/state/ledger.jsonl")"
  assert_file_equal "case3 ledger lines" "1" "$lines"
  verdict="$(jq -r '.verdict' "$d/state/ledger.jsonl")"
  assert_file_equal "case3 verdict" "keep" "$verdict"
  live_batch="$(jq -r '.batch' "$d/live.json")"
  assert_file_equal "case3 live batch" "256" "$live_batch"
  current_batch="$(jq -r '.batch' "$d/state/current.json")"
  assert_file_equal "case3 current batch" "256" "$current_batch"
  last_line="$(tail -n 1 "$d/out.txt")"
  if [ "${last_line#rounds=}" != "$last_line" ]; then ok=$((ok + 1)); else fail=$((fail + 1)); echo "case3 last line does not start with rounds=" >&2; fi
}

CASES=(case1_fail_unsigned case2_fail_apply_unset case3_ok_keep)
for c in "${CASES[@]}"; do
  "$c"
done

printf 'ok=%d fail=%d\n' "$ok" "$fail"
exit "$fail"
