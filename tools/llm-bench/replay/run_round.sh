#!/usr/bin/env bash
set -u

# Usage: run_round.sh <manifest.jsonl> <out.json>

if [ $# -ne 2 ]; then
  echo "usage: run_round.sh <manifest.jsonl> <out.json>" >&2
  exit 2
fi

manifest="$1"
out="$2"

# RSI_BENCH_CMD must be set and non-empty
if [ -z "${RSI_BENCH_CMD:-}" ]; then
  echo "RSI_BENCH_CMD not set" >&2
  exit 7
fi

# Manifest must exist
if [ ! -f "$manifest" ]; then
  echo "missing manifest: $manifest" >&2
  exit 2
fi

manifest_dir=$(dirname "$manifest")

# Temp dir for bench outputs; removed on any exit so a jq failure
# does not leave files behind
tmpdir=$(mktemp -d)
trap 'rm -rf "$tmpdir"' EXIT
tmp_raw="$tmpdir/raw"
tmp_out="$tmpdir/out"
tmp_toks="$tmpdir/toks"
tmp_pass="$tmpdir/pass"

# bench_run: invoke $RSI_BENCH_CMD with prompt_file, append key=value lines to temp files
bench_run() {
  local prompt_file="$1"
  local raw_file="$tmp_raw"

  "$RSI_BENCH_CMD" "$prompt_file" > "$raw_file"

  # Parse key=value lines from raw output
  while IFS= read -r line; do
    case "$line" in
      out=*)
        echo "${line#out=}" >> "$tmp_out"
        ;;
      toks=*)
        echo "${line#toks=}" >> "$tmp_toks"
        ;;
      pass=*)
        echo "${line#pass=}" >> "$tmp_pass"
        ;;
    esac
  done < "$raw_file"
}

# Accumulate results
g_ok=1
g_seen=0
t_toks_list=""
q_pass_sum=0

# Process manifest
line_num=0
while IFS= read -r line || [ -n "$line" ]; do
  line_num=$((line_num + 1))

  # Skip blank lines
  if [ -z "$line" ]; then
    continue
  fi

  # Parse JSON with jq
  class=$(echo "$line" | jq -r '.class' 2>/dev/null)
  prompt_file=$(echo "$line" | jq -r '.prompt_file' 2>/dev/null)

  # Validate JSON parse succeeded and both fields exist
  if [ -z "$class" ] || [ "$class" = "null" ] || [ -z "$prompt_file" ] || [ "$prompt_file" = "null" ]; then
    echo "bad manifest line $line_num" >&2
    exit 2
  fi

  # Resolve prompt_file relative to manifest directory
  if [[ "$prompt_file" != /* ]]; then
    prompt_file="$manifest_dir/$prompt_file"
  fi

  if [ "$class" = "G" ]; then
    g_seen=1
    # Run 3 times, check if all three runs produced identical outputs
    g_runs=()
    for _ in {1..3}; do
      : > "$tmp_out"
      bench_run "$prompt_file"
      out_val=$(cat "$tmp_out" | head -n 1)
      g_runs+=("$out_val")
    done

    # Check if all three are identical
    all_same="true"
    for i in "${g_runs[@]:1}"; do
      if [ "$i" != "${g_runs[0]}" ]; then
        all_same="false"
        break
      fi
    done

    # g_identical is true only if at least one G prompt was seen AND every
    # G prompt's three runs were identical; once any prompt differs, g_ok
    # stays 0 and is never set back.
    if [ "$all_same" != "true" ]; then
      g_ok=0
    fi

  elif [ "$class" = "T" ]; then
    # Run 3 times, collect toks values
    for _ in {1..3}; do
      : > "$tmp_toks"
      bench_run "$prompt_file"
      if [ -s "$tmp_toks" ]; then
        toks_val=$(cat "$tmp_toks" | head -n 1)
        t_toks_list="$t_toks_list $toks_val"
      fi
    done

  elif [ "$class" = "Q" ]; then
    # Run once, collect pass value
    : > "$tmp_pass"
    bench_run "$prompt_file"
    if [ -s "$tmp_pass" ]; then
      pass_val=$(cat "$tmp_pass" | head -n 1)
      q_pass_sum=$((q_pass_sum + pass_val))
    fi
  fi

done < "$manifest"

# Compute t_median_toks
t_median_toks="0"
if [ -n "$t_toks_list" ]; then
  t_median_toks=$(echo "$t_toks_list" | tr ' ' '\n' | grep -v '^$' | sort -n | awk '
    BEGIN { count = 0 }
    { vals[count++] = $1 }
    END {
      if (count == 0) {
        print 0
      } else if (count % 2 == 1) {
        print vals[(count - 1) / 2]
      } else {
        mid1 = vals[count / 2 - 1]
        mid2 = vals[count / 2]
        print (mid1 + mid2) / 2
      }
    }
  ')
fi

# g_identical: true only if at least one G prompt and every one identical
g_identical="false"
if [ "$g_seen" = "1" ] && [ "$g_ok" = "1" ]; then
  g_identical="true"
fi

# Write output JSON
jq -cn \
  --argjson g_identical "$g_identical" \
  --argjson t_median_toks "$t_median_toks" \
  --argjson q_pass "$q_pass_sum" \
  '{g_identical: $g_identical, t_median_toks: $t_median_toks, q_pass: $q_pass}' > "$out"

exit 0
