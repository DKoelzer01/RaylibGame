#!/usr/bin/env bash
set -u

# Append-only round ledger and night caps for RSI loop A (#4220 slice 3)

usage() {
  echo "Usage: $0 <sub> ..." >&2
  exit 1
}

# Run id: when RSI_RUN_ID is set, append stamps it on each row and caps/summary
# count only rows carrying that id. Unset = legacy behaviour (all rows count).
RUN_ID="${RSI_RUN_ID:-}"

# global temp file variable
tmpfile=""

# trap to clean up temp files on exit
cleanup() {
  rm -f "$tmpfile" 2>/dev/null || true
}
trap cleanup EXIT

cmd_append() {
  local state_dir="$1"
  local row_file="$2"
  
  # validate state-dir and row file exist as arguments
  if [ -z "$state_dir" ] || [ -z "$row_file" ]; then
    usage
  fi
  
  # check row file readable
  if [ ! -r "$row_file" ]; then
    echo "append: bad row file: cannot read" >&2
    exit 1
  fi
  
  # validate exactly one JSON object
  local length
  length=$(jq -s 'length' "$row_file" 2>/dev/null) || {
    echo "append: bad row file: expected exactly one JSON object" >&2
    exit 1
  }
  if [ "$length" != "1" ]; then
    echo "append: bad row file: expected exactly one JSON object" >&2
    exit 1
  fi
  
  # type checks per field — loop over all required fields
  for f in round ts_utc config_hash verdict reason t_median_toks q_pass g_identical; do
    case "$f" in
      round)
        type_check='type == "number" and (. == floor)' ;;
      ts_utc|config_hash|reason)
        type_check='type == "string"' ;;
      verdict)
        type_check='type == "string" and (. == "keep" or . == "rollback")' ;;
      t_median_toks|q_pass)
        type_check='type == "number"' ;;
      g_identical)
        type_check='type == "boolean"' ;;
    esac
    jq -e "(.$f | $type_check)" "$row_file" >/dev/null 2>&1
    rc=$?
    if [ $rc -ne 0 ]; then
      if [ "$f" = "verdict" ]; then
        echo "append: bad field verdict: must be \"keep\" or \"rollback\"" >&2
      else
        echo "append: bad field $f: missing or wrong type" >&2
      fi
      exit 1
    fi
  done
  
  # check control characters in string fields
  # ts_utc, config_hash, reason: no code point < 32 or == 127
  for field in ts_utc config_hash reason; do
    local has_control
    has_control=$(jq -e "(.$field | explode | map(select(. < 32 or . == 127)) | length == 0)" "$row_file" 2>/dev/null)
    rc=$?
    if [ $rc -ne 0 ] || [ "$has_control" != "true" ]; then
      echo "append: bad field $field: control character" >&2
      exit 1
    fi
  done
  
  # build the compact line with jq (never printf of untrusted values)
  local line
  line=$(jq -nc \
    --argjson round "$(jq -c '.round' "$row_file")" \
    --arg ts_utc "$(jq -r '.ts_utc' "$row_file")" \
    --arg config_hash "$(jq -r '.config_hash' "$row_file")" \
    --arg verdict "$(jq -r '.verdict' "$row_file")" \
    --arg reason "$(jq -r '.reason' "$row_file")" \
    --argjson t "$(jq -c '.t_median_toks' "$row_file")" \
    --argjson q "$(jq -c '.q_pass' "$row_file")" \
    --argjson g "$(jq -c '.g_identical' "$row_file")" \
    --arg run_id "$RUN_ID" \
    '{round:$round,ts_utc:$ts_utc,config_hash:$config_hash,verdict:$verdict,reason:$reason,t_median_toks:$t,q_pass:$q,g_identical:$g} + (if $run_id == "" then {} else {run_id:$run_id} end)') || {
    echo "append: bad row file: expected exactly one JSON object" >&2
    exit 1
  }
  
  # create state directory only now that the row is valid
  mkdir -p "$state_dir" 2>/dev/null || {
    echo "append: bad state dir: cannot create" >&2
    exit 1
  }

  # append to ledger
  printf '%s\n' "$line" >> "$state_dir/ledger.jsonl"
  exit 0
}

cmd_caps() {
  local state_dir="$1"
  local max_rounds="$2"
  local max_hours="$3"
  local start_utc="$4"
  
  # validate arguments present
  if [ -z "$state_dir" ] || [ -z "$max_rounds" ] || [ -z "$max_hours" ] || [ -z "$start_utc" ]; then
    usage
  fi
  
  # validate max_rounds: non-negative integer
  if ! echo "$max_rounds" | grep -qE '^[0-9]+$'; then
    echo "caps: bad argument: max_rounds=$max_rounds" >&2
    exit 1
  fi
  
  # validate max_hours: non-negative integer
  if ! echo "$max_hours" | grep -qE '^[0-9]+$'; then
    echo "caps: bad argument: max_hours=$max_hours" >&2
    exit 1
  fi
  
  # validate start_utc format
  if ! echo "$start_utc" | grep -qE '^[0-9]{4}-[0-9]{2}-[0-9]{2}T[0-9]{2}:[0-9]{2}:[0-9]{2}Z$'; then
    echo "caps: bad start-utc: $start_utc" >&2
    exit 1
  fi
  
  # check date conversion
  local start_epoch
  start_epoch=$(date -u -d "$start_utc" +%s 2>/dev/null) || {
    echo "caps: bad start-utc: $start_utc" >&2
    exit 1
  }
  
  # count rows in ledger (missing file counts as 0)
  local row_count=0
  local ledger="$state_dir/ledger.jsonl"
  if [ -f "$ledger" ]; then
    row_count=$(jq -s --arg rid "$RUN_ID" '[.[] | select($rid == "" or .run_id == $rid)] | length' "$ledger" 2>/dev/null) || row_count=0
  fi
  
  # check stop-rounds first
  if [ "$row_count" -ge "$max_rounds" ]; then
    echo "stop-rounds"
    exit 0
  fi
  
  # check stop-hours
  local now_epoch
  now_epoch=$(date -u +%s)
  
  # compute hours elapsed using awk for float math
  local elapsed_hours
  elapsed_hours=$(awk "BEGIN { printf \"%.10f\", ($now_epoch - $start_epoch) / 3600.0 }")
  
  if awk "BEGIN { exit !($elapsed_hours >= $max_hours) }"; then
    echo "stop-hours"
    exit 0
  fi
  
  echo "ok"
  exit 0
}

cmd_summary() {
  local state_dir="$1"
  
  if [ -z "$state_dir" ]; then
    usage
  fi
  
  local ledger="$state_dir/ledger.jsonl"
  local rounds=0
  local keeps=0
  local rollbacks=0
  local best="-"
  
  if [ -f "$ledger" ]; then
    local sel='[.[] | select($rid == "" or .run_id == $rid)]'
    rounds=$(jq -s --arg rid "$RUN_ID" "$sel | length" "$ledger" 2>/dev/null) || rounds=0
    keeps=$(jq -s --arg rid "$RUN_ID" "$sel | [.[] | select(.verdict == \"keep\")] | length" "$ledger" 2>/dev/null) || keeps=0
    rollbacks=$(jq -s --arg rid "$RUN_ID" "$sel | [.[] | select(.verdict == \"rollback\")] | length" "$ledger" 2>/dev/null) || rollbacks=0
    # best = highest-T keep; ties broken by higher q_pass
    best=$(jq -s -r --arg rid "$RUN_ID" "$sel | [.[] | select(.verdict == \"keep\")] | sort_by([-.t_median_toks, -.q_pass]) | if length == 0 then \"-\" else .[0].config_hash end" "$ledger" 2>/dev/null) || best="-"
  fi
  
  echo "rounds=$rounds keeps=$keeps rollbacks=$rollbacks best=$best"
  exit 0
}

# main dispatch
if [ $# -lt 1 ]; then
  usage
fi

sub="$1"
shift

case "$sub" in
  append)
    if [ $# -ne 2 ]; then
      usage
    fi
    cmd_append "$@"
    ;;
  caps)
    if [ $# -ne 4 ]; then
      usage
    fi
    cmd_caps "$@"
    ;;
  summary)
    if [ $# -ne 1 ]; then
      usage
    fi
    cmd_summary "$@"
    ;;
  *)
    usage
    ;;
esac
