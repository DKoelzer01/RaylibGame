#!/usr/bin/env bash
# RSI replay loop A driver: run overnight configuration rounds under the caps
# and safety guards for #4220 slice 4.
set -u

# Refusal gate: the allowlist must be explicitly signed off before any
# environment commands or replay rounds are considered.
if [ "${RSI_ALLOWLIST_SIGNED:-}" != "yes" ] || [ ! -f "${RSI_ALLOWLIST:-}" ]; then
  echo "allowlist not signed off" >&2
  exit 8
fi

# These are invoked later as single words ("$RSI_APPLY_CMD" "$arg"), so callers
# pass an executable path, never a multi-word command string.
for var in RSI_APPLY_CMD RSI_RESTORE_CMD RSI_BENCH_CMD; do
  if [ -z "${!var:-}" ]; then
    echo "$var not set" >&2
    exit 7
  fi
done

for f in "$RSI_ALLOWLIST" "$RSI_MANIFEST" "$RSI_BASELINE"; do
  if [ ! -f "$f" ]; then
    echo "missing file: $f" >&2
    exit 1
  fi
done

# Defaults for the state directory and overnight caps.
RSI_STATE="${RSI_STATE:-${HOME}/rsi-loop-a/$(date -u +%F)}"
RSI_MAX_ROUNDS="${RSI_MAX_ROUNDS:-20}"
RSI_MAX_HOURS="${RSI_MAX_HOURS:-6}"

# Per-run id (date + start epoch + pid) so round caps and summary count only this run.
RSI_RUN_ID="${RSI_RUN_ID:-$(date -u +%F)-$(date -u +%s)-$$}"
export RSI_RUN_ID

# Resolve sibling scripts, allowing callers to override individual scripts.
SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)
CONFIG_SPACE=${RSI_CONFIG_SPACE:-$SCRIPT_DIR/config_space.sh}
PROPOSE=${RSI_PROPOSE:-$SCRIPT_DIR/propose_config.sh}
LEDGER=${RSI_LEDGER:-$SCRIPT_DIR/ledger.sh}
ROUND_RUN=${RSI_ROUND_RUN:-$SCRIPT_DIR/run_round.sh}

# Export the bench command and loop PID before invoking the round runner; the
# test's bench stub uses RSI_LOOP_A_PID to kill the loop.
export RSI_BENCH_CMD
export RSI_LOOP_A_PID=$$

mkdir -p "$RSI_STATE" "$RSI_STATE/rounds"

# Validate the signed allowlist once before entering any rounds.
bash "$CONFIG_SPACE" "$RSI_ALLOWLIST" >/dev/null
rc=$?
if [ "$rc" -eq 2 ]; then
  exit 2
elif [ "$rc" -ne 0 ]; then
  echo "allowlist validation failed: $RSI_ALLOWLIST" >&2
  exit 1
fi

if [ ! -f "$RSI_STATE/current.json" ]; then
  printf '{}\n' > "$RSI_STATE/current.json"
fi

start_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)

NEED_RESTORE=0

on_exit() {
  local signal_name="$1"

  if [ "$NEED_RESTORE" -eq 1 ]; then
    "$RSI_RESTORE_CMD" "$RSI_STATE/snap.json"
    echo "restored snapshot on exit" >&2
    NEED_RESTORE=0
  fi

  if [ "$signal_name" = "INT" ] || [ "$signal_name" = "TERM" ]; then
    exit 1
  fi
}

trap 'on_exit EXIT' EXIT
trap 'on_exit INT' INT
trap 'on_exit TERM' TERM

# ---- round loop below ----

# One round runs under the overnight caps. The proposal step owns configuration
# search, so stop when it exhausts the signed space instead of treating that as
# an error.
R=1
while true; do
  caps_out=$(mktemp)
  bash "$LEDGER" caps "$RSI_STATE" "$RSI_MAX_ROUNDS" "$RSI_MAX_HOURS" "$start_utc" >"$caps_out"
  rc=$?
  if [ "$rc" -ne 0 ] || [ "$(cat "$caps_out")" != "ok" ]; then
    rm -f "$caps_out"
    break
  fi
  rm -f "$caps_out"

  echo "round $R starting" >&2

  # Snapshot before any round mutation so rollback can always recover the input.
  cp "$RSI_STATE/current.json" "$RSI_STATE/snap.json"

  propose_stdout="$RSI_STATE/propose_round_${R}.out"
  propose_stderr="$RSI_STATE/propose_round_${R}.err"
  bash "$PROPOSE" "$RSI_ALLOWLIST" "$RSI_STATE/current.json" "$RSI_STATE" "$R" >"$propose_stdout" 2>"$propose_stderr"
  rc=$?
  if [ "$rc" -eq 3 ]; then
    echo "config space exhausted" >&2
    break
  elif [ "$rc" -ne 0 ]; then
    echo "propose failed: $rc" >&2
    exit 1
  fi

  NEED_RESTORE=1
  "$RSI_APPLY_CMD" "$RSI_STATE/candidate.json"
  if [ "$?" -ne 0 ]; then
    verdict=rollback
    reason="apply failed"
    "$RSI_RESTORE_CMD" "$RSI_STATE/snap.json"
    NEED_RESTORE=0

    config_hash=$(sha256sum "$RSI_STATE/candidate.json" | awk '{print $1}')
    ts_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)
    jq -cn \
      --argjson round "$R" \
      --arg ts_utc "$ts_utc" \
      --arg config_hash "$config_hash" \
      --arg verdict "$verdict" \
      --arg reason "$reason" \
      '{round: $round, ts_utc: $ts_utc, config_hash: $config_hash, verdict: $verdict, reason: $reason, t_median_toks: 0, q_pass: 0, g_identical: false}' \
      > "$RSI_STATE/last_row.json"
    bash "$LEDGER" append "$RSI_STATE" "$RSI_STATE/last_row.json"
    rc=$?
    if [ "$rc" -ne 0 ]; then
      echo "ledger append failed: $rc" >&2
      exit 1
    fi

    R=$((R + 1))
    continue
  fi

  bash "$ROUND_RUN" "$RSI_MANIFEST" "$RSI_STATE/rounds/$R.json"
  rc=$?
  if [ "$rc" -ne 0 ]; then
    "$RSI_RESTORE_CMD" "$RSI_STATE/snap.json"
    NEED_RESTORE=0

    config_hash=$(sha256sum "$RSI_STATE/candidate.json" | awk '{print $1}')
    ts_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)
    jq -cn \
      --argjson round "$R" \
      --arg ts_utc "$ts_utc" \
      --arg config_hash "$config_hash" \
      --arg verdict "rollback" \
      --arg reason "bench failed (exit $rc)" \
      '{round: $round, ts_utc: $ts_utc, config_hash: $config_hash, verdict: $verdict, reason: $reason, t_median_toks: 0, q_pass: 0, g_identical: false}' \
      > "$RSI_STATE/last_row.json"
    bash "$LEDGER" append "$RSI_STATE" "$RSI_STATE/last_row.json"
    rc=$?
    if [ "$rc" -ne 0 ]; then
      echo "ledger append failed: $rc" >&2
      exit 1
    fi

    bash "$LEDGER" summary "$RSI_STATE"
    exit 0
  fi

  gate_out=$(mktemp)
  bash "$SCRIPT_DIR/gate.sh" "$RSI_BASELINE" "$RSI_STATE/rounds/$R.json" >"$gate_out"
  rc=$?
  gate_verdict_line=$(sed -n '1p' "$gate_out")
  if [ "$rc" -ne 0 ] || { [ "$gate_verdict_line" != "keep" ] && [ "$gate_verdict_line" != "rollback" ]; }; then
    rm -f "$gate_out"
    "$RSI_RESTORE_CMD" "$RSI_STATE/snap.json"
    NEED_RESTORE=0

    config_hash=$(sha256sum "$RSI_STATE/candidate.json" | awk '{print $1}')
    ts_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)
    jq -cn \
      --argjson round "$R" \
      --arg ts_utc "$ts_utc" \
      --arg config_hash "$config_hash" \
      --arg verdict "rollback" \
      --arg reason "gate failed (exit $rc)" \
      '{round: $round, ts_utc: $ts_utc, config_hash: $config_hash, verdict: $verdict, reason: $reason, t_median_toks: 0, q_pass: 0, g_identical: false}' \
      > "$RSI_STATE/last_row.json"
    bash "$LEDGER" append "$RSI_STATE" "$RSI_STATE/last_row.json"
    rc=$?
    if [ "$rc" -ne 0 ]; then
      echo "ledger append failed: $rc" >&2
      exit 1
    fi

    bash "$LEDGER" summary "$RSI_STATE"
    exit 0
  fi

  verdict=$(sed -n '1p' "$gate_out")
  reason=$(sed -n '2p' "$gate_out")
  rm -f "$gate_out"

  if [ "$verdict" = "keep" ]; then
    cp "$RSI_STATE/current.json" "$RSI_STATE/prev.json"
    cp "$RSI_STATE/candidate.json" "$RSI_STATE/current.json"
  else
    "$RSI_RESTORE_CMD" "$RSI_STATE/snap.json"
  fi
  NEED_RESTORE=0

  config_hash=$(sha256sum "$RSI_STATE/candidate.json" | awk '{print $1}')
  ts_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)
  t_median_toks=$(jq -r '.t_median_toks' "$RSI_STATE/rounds/$R.json")
  q_pass=$(jq -r '.q_pass' "$RSI_STATE/rounds/$R.json")
  g_identical=$(jq -r '.g_identical' "$RSI_STATE/rounds/$R.json")
  jq -cn \
    --argjson round "$R" \
    --arg ts_utc "$ts_utc" \
    --arg config_hash "$config_hash" \
    --arg verdict "$verdict" \
    --arg reason "$reason" \
    --argjson t_median_toks "$t_median_toks" \
    --argjson q_pass "$q_pass" \
    --argjson g_identical "$g_identical" \
    '{round: $round, ts_utc: $ts_utc, config_hash: $config_hash, verdict: $verdict, reason: $reason, t_median_toks: $t_median_toks, q_pass: $q_pass, g_identical: $g_identical}' \
    > "$RSI_STATE/last_row.json"
  bash "$LEDGER" append "$RSI_STATE" "$RSI_STATE/last_row.json"
  rc=$?
  if [ "$rc" -ne 0 ]; then
    echo "ledger append failed: $rc" >&2
    exit 1
  fi

  echo "round $R finished: $verdict" >&2
  R=$((R + 1))
done

bash "$LEDGER" summary "$RSI_STATE"

exit 0
