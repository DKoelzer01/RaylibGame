#!/usr/bin/env bash
# Preflight before a loop A night. Prints one line per check, exits nonzero on
# the first failing group so a broken night config is never launched.
set -u

fail=0
fail8=0
fail7=0

# 1. required tools
for t in bash jq awk mktemp; do
  if command -v "$t" >/dev/null 2>&1; then
    echo "ok: tool $t"
  else
    echo "fail: tool $t"
    fail=1
  fi
done

# 2. allowlist file: set, control-character free, existing regular file
v="${RSI_ALLOWLIST-}"
if [ -n "$v" ] && [[ ! $v =~ [[:cntrl:]] ]] && [ -f "$v" ]; then
  echo "ok: allowlist file"
else
  echo "fail: allowlist file missing or invalid"
  fail=1
fi

# 3. allowlist must be explicitly signed
if [ "${RSI_ALLOWLIST_SIGNED-}" = "yes" ]; then
  echo "ok: allowlist signed"
else
  echo "fail: allowlist not signed"
  fail=1
  fail8=1
fi

# 4. commands: set, first word found in PATH or an executable path
for var in RSI_APPLY_CMD RSI_RESTORE_CMD RSI_BENCH_CMD; do
  value="${!var-}"
  if [ -z "$value" ]; then
    echo "fail: $var not set"
    fail=1
    fail7=1
    continue
  fi
  read -r first _ <<<"$value"
  if [[ $value =~ [[:cntrl:]] ]]; then
    echo "fail: $var not executable"
    fail=1
  elif ! command -v "$first" >/dev/null 2>&1 && [ ! -x "$first" ]; then
    echo "fail: $var not executable"
    fail=1
  else
    echo "ok: $var"
  fi
done

# 5. baseline and manifest files: same rule as the allowlist file
v="${RSI_BASELINE-}"
if [ -n "$v" ] && [[ ! $v =~ [[:cntrl:]] ]] && [ -f "$v" ]; then
  echo "ok: baseline file"
else
  echo "fail: baseline file missing or invalid"
  fail=1
fi
v="${RSI_MANIFEST-}"
if [ -n "$v" ] && [[ ! $v =~ [[:cntrl:]] ]] && [ -f "$v" ]; then
  echo "ok: manifest file"
else
  echo "fail: manifest file missing or invalid"
  fail=1
fi

if [ "$fail8" -ne 0 ]; then
  exit 8
fi
if [ "$fail7" -ne 0 ]; then
  exit 7
fi
if [ "$fail" -ne 0 ]; then
  exit 1
fi

# single-quote each value for the launch line; embedded quotes use '\''.
a="${RSI_ALLOWLIST-}"; m="${RSI_MANIFEST-}"; b="${RSI_BASELINE-}"
ap="${RSI_APPLY_CMD-}"; rs="${RSI_RESTORE_CMD-}"; be="${RSI_BENCH_CMD-}"
echo "RSI_ALLOWLIST='${a//\'/\'\\\'\'}' RSI_MANIFEST='${m//\'/\'\\\'\'}' RSI_BASELINE='${b//\'/\'\\\'\'}' RSI_APPLY_CMD='${ap//\'/\'\\\'\'}' RSI_RESTORE_CMD='${rs//\'/\'\\\'\'}' RSI_BENCH_CMD='${be//\'/\'\\\'\'}' bash tools/llm-bench/replay/loop_a.sh"
