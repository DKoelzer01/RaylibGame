#!/usr/bin/env bash
# Fixture tests for night_setup.sh: each case sets the same valid environment,
# tweaks one variable or file, then checks all output lines and the exit code.
set -u

SCRIPT="$(cd "$(dirname "$0")/.." && pwd)/night_setup.sh"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT

cases=0
fails=0

okout="ok: tool bash
ok: tool jq
ok: tool awk
ok: tool mktemp
ok: allowlist file
ok: allowlist signed
ok: RSI_APPLY_CMD
ok: RSI_RESTORE_CMD
ok: RSI_BENCH_CMD
ok: baseline file
ok: manifest file"

# Create a valid environment for every check. The commands are executable no-op
# scripts, so path checks pass without running any benchmark work.
env_case() {
  mkdir -p "$tmp/bin"
  for cmd in apply restore bench; do
    printf '#!/usr/bin/env bash\nexit 0\n' > "$tmp/bin/$cmd.sh"
    chmod +x "$tmp/bin/$cmd.sh"
  done

  printf '{"cmd":"ok"}\n' > "$tmp/allowlist.jsonl"
  printf '{"t_median_toks":100,"q_pass":true}\n' > "$tmp/baseline.json"
  printf '{"g_identical":true,"t_median_toks":100,"q_pass":true}\n' > "$tmp/manifest.jsonl"

  export RSI_ALLOWLIST="$tmp/allowlist.jsonl"
  export RSI_MANIFEST="$tmp/manifest.jsonl"
  export RSI_BASELINE="$tmp/baseline.json"
  export RSI_APPLY_CMD="$tmp/bin/apply.sh"
  export RSI_RESTORE_CMD="$tmp/bin/restore.sh"
  export RSI_BENCH_CMD="$tmp/bin/bench.sh"
  export RSI_ALLOWLIST_SIGNED=yes
}

# expect NAME WANT_OUT WANT_ERR WANT_RC compares full stdout, stderr and rc.
expect() {
  cases=$((cases + 1))
  local name="$1" want_out="$2" want_err="$3" want_rc="$4"
  local got_out got_err
  got_out="$(cat "$tmp/out")"
  got_err="$(cat "$tmp/err")"
  if [ "$got_out" = "$want_out" ] && [ "$got_err" = "$want_err" ] && [ "$rc" = "$want_rc" ]; then
    printf 'ok %s\n' "$name"
  else
    printf 'FAIL %s: got rc=%s out="%s" err="%s", want rc=%s out="%s" err="%s"\n' \
      "$name" "$rc" "$got_out" "$got_err" "$want_rc" "$want_out" "$want_err"
    fails=$((fails + 1))
  fi
}

# Run night_setup.sh after the environment has been set or tweaked.
run() {
  bash "$SCRIPT" >"$tmp/out" 2>"$tmp/err"
  rc=$?
}

# Case 1: valid configuration prints the loop A command line.
env_case
run
expected_out="$okout
RSI_ALLOWLIST='$tmp/allowlist.jsonl' RSI_MANIFEST='$tmp/manifest.jsonl' RSI_BASELINE='$tmp/baseline.json' RSI_APPLY_CMD='$tmp/bin/apply.sh' RSI_RESTORE_CMD='$tmp/bin/restore.sh' RSI_BENCH_CMD='$tmp/bin/bench.sh' bash tools/llm-bench/replay/loop_a.sh"
expect all-ok "$expected_out" '' 0

# Case 2: an unsigned allowlist is a preflight failure, with exit code 8.
env_case
export RSI_ALLOWLIST_SIGNED=no
run
expected_out="${okout/ok: allowlist signed/fail: allowlist not signed}"
expect unsigned "$expected_out" '' 8

# Case 3: an unset command is a preflight failure, with exit code 7.
env_case
unset RSI_APPLY_CMD
run
expected_out="${okout/ok: RSI_APPLY_CMD/fail: RSI_APPLY_CMD not set}"
expect apply-unset "$expected_out" '' 7

# Case 4: restore command must be executable.
env_case
chmod -x "$tmp/bin/restore.sh"
run
expected_out="${okout/ok: RSI_RESTORE_CMD/fail: RSI_RESTORE_CMD not executable}"
expect restore-not-executable "$expected_out" '' 1

# Case 5: the allowlist file must exist.
env_case
rm "$tmp/allowlist.jsonl"
run
expected_out="${okout/ok: allowlist file/fail: allowlist file missing or invalid}"
expect missing-allowlist "$expected_out" '' 1

# Case 6: the manifest file must exist.
env_case
rm "$tmp/manifest.jsonl"
run
expected_out="${okout/ok: manifest file/fail: manifest file missing or invalid}"
expect missing-manifest "$expected_out" '' 1

# Case 7: a control character in the manifest path makes it invalid.
env_case
export RSI_MANIFEST="$tmp/man"$'\n'ifest
cp "$tmp/manifest.jsonl" "$RSI_MANIFEST"
run
expected_out="${okout/ok: manifest file/fail: manifest file missing or invalid}"
expect manifest-control-char "$expected_out" '' 1

# Case 8: the baseline path must be nonempty.
env_case
export RSI_BASELINE=
run
expected_out="${okout/ok: baseline file/fail: baseline file missing or invalid}"
expect baseline-empty "$expected_out" '' 1

# Case 9: a control character in a command variable is rejected.
env_case
export RSI_BENCH_CMD="$tmp/bin/bench.sh"$'\n'x
run
expected_out="${okout/ok: RSI_BENCH_CMD/fail: RSI_BENCH_CMD not executable}"
expect bench-control-char "$expected_out" '' 1

# Case 10: a directory is not a valid allowlist file.
env_case
export RSI_ALLOWLIST="$tmp/bin"
run
expected_out="${okout/ok: allowlist file/fail: allowlist file missing or invalid}"
expect allowlist-directory "$expected_out" '' 1

printf 'test-night-setup: %d cases, %d failures\n' "$cases" "$fails"
exit "$fails"
