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
