#!/usr/bin/env bash
# RSI replay proposal generator: pick the first untried configuration knob value
# from the allowlist and write candidate/record files.
#
# Usage: propose_config.sh <allowlist.jsonl> <current.json> <state-dir> <round>
#
# stdout: the candidate row (JSON object with current config overridden).
# Exit 0 proposed; 1 usage/missing file/bad allowlist line/bad round/bad current.json;
# 2 malformed tried.jsonl line; 3 space exhausted.
set -u

if [ "$#" -ne 4 ]; then
  echo "usage: propose_config.sh <allowlist.jsonl> <current.json> <state-dir> <round>" >&2
  exit 1
fi

allowlist="$1"
current="$2"
state_dir="$3"
round="$4"

# Validate file existence before doing anything else.
if [ ! -f "$allowlist" ]; then
  echo "missing file: $allowlist" >&2
  exit 1
fi
if [ ! -f "$current" ]; then
  echo "missing file: $current" >&2
  exit 1
fi

# Validate round is a positive integer.
if ! echo "$round" | grep -qE '^[1-9][0-9]*$'; then
  echo "invalid round: $round" >&2
  exit 1
fi

# Validate every allowlist line.  Each line must be an object with:
#   knob  - string with no control characters (code points 0x00-0x1f, 0x7f)
#   type  - one of int, float, bool, string
#   values - non-empty array whose elements match the declared type
#   gate  - "none" or "user"
# The control-character check uses explode to inspect code points directly
# because jq 1.7 Oniguruma does not decode \uXXXX inside test() regexes.
line_num=0
while IFS= read -r line; do
  line_num=$((line_num + 1))
  if ! echo "$line" | jq -e '
    type == "object"
    and (.knob | type) == "string"
    and ((.knob | explode | any(. < 32 or . == 127)) | not)
    and ((.type // "") | IN("int", "float", "bool", "string"))
    and (.values | type) == "array"
    and (.values | length) > 0
    and (
      (.type == "int"   and (.values | all(type == "number" and . == (. | floor))))
      or (.type == "float" and (.values | all(type == "number")))
      or (.type == "bool"  and (.values | all(type == "boolean")))
      or (.type == "string" and (.values | all(type == "string")))
    )
    and ((.gate // "") | IN("none", "user"))
  ' >/dev/null 2>&1; then
    echo "invalid allowlist line: $line_num" >&2
    exit 1
  fi
done < "$allowlist"

# Validate current.json is a JSON object.
if ! jq -e 'type=="object"' "$current" >/dev/null 2>&1; then
  echo "invalid current config: $current" >&2
  exit 1
fi

mkdir -p "$state_dir"

# Temporary file for the tried-set (knob + compact-JSON new value).
tried_tmp="$(mktemp)"
trap 'rm -f "$tried_tmp"' EXIT

# If a tried.jsonl exists, validate every line and populate the tried set.
tried_file="$state_dir/tried.jsonl"
if [ -f "$tried_file" ]; then
  tline=0
  while IFS= read -r tline_content; do
    tline=$((tline + 1))
    if ! echo "$tline_content" | jq -e '
      type == "object"
      and (.knob | type) == "string"
      and has("new")
    ' >/dev/null 2>&1; then
      echo "invalid tried.jsonl line: $tline" >&2
      exit 2
    fi
    # Store "knob\t<compact JSON of new value>" for set membership testing.
    echo "$tline_content" | jq -r '(.knob) + "\t" + (.new | tojson)' >> "$tried_tmp"
  done < "$tried_file"
fi

# Walk eligible pairs (gate=="none") in allowlist order, values in listed order.
# Find the first pair not already in the tried set.
found=0
while IFS= read -r aline; do
  gate_val="$(echo "$aline" | jq -r '.gate')"
  if [ "$gate_val" != "none" ]; then
    continue
  fi
  knob="$(echo "$aline" | jq -r '.knob')"
  n_values="$(echo "$aline" | jq '.values | length')"
  for ((vi=0; vi<n_values; vi++)); do
    val="$(echo "$aline" | jq -c ".values[$vi]")"
    key="${knob}	${val}"
    if ! grep -qFx "$key" "$tried_tmp" 2>/dev/null; then
      found=1
      break 2
    fi
  done
done < "$allowlist"

if [ "$found" -eq 0 ]; then
  echo "space exhausted" >&2
  exit 3
fi

# Compute old value from current config (null if key absent).
old="$(jq -c --arg k "$knob" '.[$k] // null' "$current")"

# Build the candidate row: current config with the chosen knob overridden.
candidate="$(jq -c --arg k "$knob" --argjson v "$val" '.[$k] = $v' "$current")"

# Write candidate.json.
printf '%s\n' "$candidate" > "$state_dir/candidate.json"

# Build the record for proposals/tried logs.
record="$(jq -nc --argjson round "$round" --arg knob "$knob" --argjson old "$old" --argjson new "$val" \
  '{round:$round, knob:$knob, old:$old, new:$new}')"

# Append record to proposals.jsonl and tried.jsonl.
printf '%s\n' "$record" >> "$state_dir/proposals.jsonl"
printf '%s\n' "$record" >> "$state_dir/tried.jsonl"

# Print the candidate row to stdout.
printf '%s\n' "$candidate"
exit 0
