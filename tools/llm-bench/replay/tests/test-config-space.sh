#!/usr/bin/env bash
# Cases for config_space.sh: the eligible space, gate exclusion, blank-line skipping and every bad-line and usage error.
SCRIPT="$(cd "$(dirname "$0")/.." && pwd)/config_space.sh"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

cases=0
fails=0

# run NAME WANT_OUT WANT_ERR WANT_RC -- args...: capture stdout and stderr, compare both and the exit code in full.
run() {
    name="$1"; want_out="$2"; want_err="$3"; want_rc="$4"
    shift 4
    [ "$1" = "--" ] && shift
    cases=$((cases + 1))
    bash "$SCRIPT" "$@" >"$tmp/out" 2>"$tmp/err"
    rc=$?
    out="$(cat "$tmp/out")"
    err="$(cat "$tmp/err")"
    if [ "$out" = "$want_out" ] && [ "$err" = "$want_err" ] && [ "$rc" -eq "$want_rc" ]; then
        echo "ok $name"
    else
        fails=$((fails + 1))
        echo "FAIL $name: rc $rc want $want_rc; out '$out' want '$want_out'; err '$err' want '$want_err'"
    fi
}

# ok-basic: two ungated knobs are printed in order.
printf '%s\n' '{"knob":"threads","type":"int","values":[4,8],"gate":"none"}' '{"knob":"fast","type":"bool","values":[true,false],"gate":"none"}' > "$tmp/basic.jsonl"
run ok-basic $'OK 2 knobs\nthreads\tint\t4,8\nfast\tbool\ttrue,false' 'excluded: 0 user-gated' 0 -- "$tmp/basic.jsonl"

# ok-gate-excluded: a user-gated knob is excluded and counted on stderr.
printf '%s\n' '{"knob":"threads","type":"int","values":[4,8],"gate":"none"}' '{"knob":"experts","type":"int","values":[2],"gate":"user"}' > "$tmp/gate.jsonl"
run ok-gate-excluded $'OK 1 knobs\nthreads\tint\t4,8' 'excluded: 1 user-gated' 0 -- "$tmp/gate.jsonl"

# fail-bad-line: invalid JSON stops with the line number.
printf '%s\n' '{"knob":"a","type":"int","values":[1],"gate":"none"}' '{"knob": }' > "$tmp/bad.jsonl"
run fail-bad-line '' 'FAIL: bad line 2: invalid JSON' 2 -- "$tmp/bad.jsonl"

# fail-empty: only a user-gated knob leaves no eligible space.
printf '%s\n' '{"knob":"experts","type":"int","values":[2],"gate":"user"}' > "$tmp/empty.jsonl"
run fail-empty '' 'FAIL: eligible space empty' 2 -- "$tmp/empty.jsonl"

# fail-missing-file: a non-existent allowlist is a usage error.
run fail-missing-file '' "FAIL: allowlist not a regular file: $tmp/nope.jsonl" 1 -- "$tmp/nope.jsonl"

# fail-knob-tab: a knob name containing a decoded TAB is rejected.
printf '%s\n' '{"knob":"a\tb","type":"int","values":[1],"gate":"none"}' > "$tmp/knob-tab.jsonl"
run fail-knob-tab '' 'FAIL: bad line 1: knob name' 2 -- "$tmp/knob-tab.jsonl"

# fail-knob-empty: an empty knob name is rejected.
printf '%s\n' '{"knob":"","type":"int","values":[1],"gate":"none"}' > "$tmp/knob-empty.jsonl"
run fail-knob-empty '' 'FAIL: bad line 1: knob name' 2 -- "$tmp/knob-empty.jsonl"

# fail-value-comma: a string value containing a comma is rejected.
printf '%s\n' '{"knob":"k","type":"string","values":["x,y"],"gate":"none"}' > "$tmp/value-comma.jsonl"
run fail-value-comma '' 'FAIL: bad line 1: string value' 2 -- "$tmp/value-comma.jsonl"

# fail-duplicate: a repeated knob name is rejected.
printf '%s\n' '{"knob":"threads","type":"int","values":[4,8],"gate":"none"}' '{"knob":"threads","type":"int","values":[2],"gate":"none"}' > "$tmp/duplicate.jsonl"
run fail-duplicate '' 'FAIL: bad line 2: duplicate knob' 2 -- "$tmp/duplicate.jsonl"

# fail-two-json: two JSON values on one line are rejected.
printf '%s\n' '{"knob":"a","type":"int","values":[1],"gate":"none"}' '{"knob":"b","type":"int","values":[1],"gate":"none"} {"knob":"c","type":"int","values":[2],"gate":"none"}' > "$tmp/two-json.jsonl"
run fail-two-json '' 'FAIL: bad line 2: not one JSON object' 2 -- "$tmp/two-json.jsonl"

# fail-schema-type: an unsupported knob type is rejected.
printf '%s\n' '{"knob":"a","type":"colour","values":[1],"gate":"none"}' > "$tmp/schema-type.jsonl"
run fail-schema-type '' 'FAIL: bad line 1: schema' 2 -- "$tmp/schema-type.jsonl"

# fail-empty-values: an empty values array is rejected.
printf '%s\n' '{"knob":"a","type":"int","values":[],"gate":"none"}' > "$tmp/empty-values.jsonl"
run fail-empty-values '' 'FAIL: bad line 1: schema' 2 -- "$tmp/empty-values.jsonl"

# fail-usage-noarg: no argument is a usage error.
run fail-usage-noarg '' 'usage: config_space.sh <allowlist.jsonl>' 1 --

# fail-usage-twoargs: more than one argument is a usage error.
run fail-usage-twoargs '' 'usage: config_space.sh <allowlist.jsonl>' 1 -- "$tmp/basic.jsonl" "x"

# ok-blank-float-string: blank lines are skipped and float/string values are printed.
printf '%s\n' '{"knob":"ratio","type":"float","values":[0.5,1.25],"gate":"none"}' '' '{"knob":"mode","type":"string","values":["fast","slow"],"gate":"none"}' '' > "$tmp/blank.jsonl"
run ok-blank-float-string $'OK 2 knobs\nratio\tfloat\t0.5,1.25\nmode\tstring\tfast,slow' 'excluded: 0 user-gated' 0 -- "$tmp/blank.jsonl"

echo "test-config-space: $cases cases, $fails failures"
exit "$fails"
