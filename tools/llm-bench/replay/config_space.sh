#!/usr/bin/env bash
# config_space.sh - read a config allowlist (JSONL) and print the eligible
# config space: one TAB-separated line per knob whose gate is "none", in
# allowlist order. Knobs with gate "user" are excluded and counted on stderr.
#
# Usage: bash config_space.sh <allowlist.jsonl>
#
# Allowlist line format (one JSON object per line):
#   {"knob":"<string>","type":"int"|"float"|"bool"|"string",
#    "values":[<allowed values, all of the declared type>],"gate":"none"|"user"}
# int values must be integers, float any number, bool booleans, string strings;
# the values array must be non-empty. Blank lines are skipped. A knob name
# must be non-empty and free of control characters (TAB, CR, ...); a string
# value must not contain a comma or a control character, because rows join
# values with commas; knob names must be unique across the file.
#
# stdout: line 1 "OK <n> knobs" (n = rows printed), then per eligible knob in
# allowlist order: <knob>\t<type>\t<comma-joined values>.
# stderr: "excluded: <m> user-gated" (m = excluded knobs).
# Exits: 0 OK; 1 usage or missing file; 2 a bad line (message names the line
# number) or an empty eligible space.
set -u

if [ "$#" -ne 1 ]; then
  echo "usage: config_space.sh <allowlist.jsonl>" >&2
  exit 1
fi

allowlist="$1"
if [ ! -f "$allowlist" ]; then
  echo "FAIL: allowlist not a regular file: $allowlist" >&2
  exit 1
fi

knobs=()
declare -A seen=()
excluded=0
n=0
while IFS= read -r line || [ -n "$line" ]; do
  n=$((n + 1))
  [[ "$line" =~ ^[[:space:]]*$ ]] && continue
  if ! jq -e 'true' <<<"$line" >/dev/null 2>&1; then
    echo "FAIL: bad line $n: invalid JSON" >&2
    exit 2
  fi
  if ! jq -es '(length == 1) and (.[0] | type) == "object"' <<<"$line" >/dev/null 2>&1; then
    echo "FAIL: bad line $n: not one JSON object" >&2
    exit 2
  fi
  if ! jq -e '
    (.knob | type) == "string"
    and (.type == "int" or .type == "float" or .type == "bool" or .type == "string")
    and ((.values | type) == "array") and (.values | length) > 0
    and (.gate == "none" or .gate == "user")
    and (.type as $t | all(.values[]; . as $v |
      ($t == "int" and ($v | type) == "number" and $v == ($v | floor))
      or ($t == "float" and ($v | type) == "number")
      or ($t == "bool" and ($v | type) == "boolean")
      or ($t == "string" and ($v | type) == "string")))
  ' <<<"$line" >/dev/null 2>&1; then
    echo "FAIL: bad line $n: schema" >&2
    exit 2
  fi
  if ! jq -e '((.knob | length) > 0) and (([.knob | explode[] | . < 32] | any) | not)' <<<"$line" >/dev/null 2>&1; then
    echo "FAIL: bad line $n: knob name" >&2
    exit 2
  fi
  if ! jq -e 'all(.values[]; (type != "string") or ((. | explode | any(. == 44 or . == 9 or . == 10 or . == 13)) | not))' <<<"$line" >/dev/null 2>&1; then
    echo "FAIL: bad line $n: string value" >&2
    exit 2
  fi
  knob_name="$(jq -r '.knob' <<<"$line")"
  if [ -n "${seen[$knob_name]+x}" ]; then
    echo "FAIL: bad line $n: duplicate knob" >&2
    exit 2
  fi
  seen["$knob_name"]=1
  if [ "$(jq -r '.gate' <<<"$line")" = "user" ]; then
    excluded=$((excluded + 1))
    continue
  fi
  type="$(jq -r '.type' <<<"$line")"
  vals="$(jq -r '.values | join(",")' <<<"$line")"
  knobs+=("$knob_name"$'\t'"$type"$'\t'"$vals")
done < "$allowlist"

if [ "${#knobs[@]}" -eq 0 ]; then
  echo "FAIL: eligible space empty" >&2
  exit 2
fi

echo "OK ${#knobs[@]} knobs"
for row in "${knobs[@]}"; do
  printf '%s\n' "$row"
done
echo "excluded: $excluded user-gated" >&2
exit 0
