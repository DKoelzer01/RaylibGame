#!/usr/bin/env bash
set -u

# Tests for fifth_select.sh: hash-based split must be disjoint, complete,
# correctly bucketed, stable under insertion, and reject bad D values.
script="$(cd "$(dirname "$0")" && pwd)/fifth_select.sh"
fail=0

fail_msg() { printf 'FAIL: %s\n' "$*" >&2; fail=1; }

input='a/x
b/y
c/z
d/w
e/v
f/u
g/t
h/s
i/r
j/q'

# Collect all five outputs; each must be disjoint, union exactly input,
# and every printed name's independently recomputed bucket must equal D.
seen=""
for d in 0 1 2 3 4; do
    out="$(printf '%s\n' "$input" | bash "$script" "$d")"
    if [ -z "$out" ] && [ "$d" = 0 ]; then :; fi
    while IFS= read -r name; do
        [ -n "$name" ] || continue
        case " $seen " in
            *" $name "*) fail_msg "name $name printed for more than one fifth" ;;
        esac
        seen="$seen $name"
        hash="$(printf '%s' "$name" | cksum | awk '{print $1}')"
        if [ $((hash % 5)) -ne "$d" ]; then
            fail_msg "name $name printed for fifth $d but bucket is $((hash % 5))"
        fi
    done <<EOF
$out
EOF
done

# Union must be exactly the input: same names, no extras, none missing.
union_sorted="$(printf '%s\n' $seen | sort)"
input_sorted="$(printf '%s\n' $input | sort)"
# The unquoted expansion above splits on whitespace; input has no spaces.
if [ "$union_sorted" != "$input_sorted" ]; then
    fail_msg "union of fifths differs from input"
fi

# Stability: inserting a new name in the middle must not move any
# original name to a different fifth.
inserted='a/x
b/y
c/z
d/w
e/v
new/middle
f/u
g/t
h/s
i/r
j/q'
for d in 0 1 2 3 4; do
    before="$(printf '%s\n' "$input" | bash "$script" "$d")"
    after="$(printf '%s\n' "$inserted" | bash "$script" "$d")"
    # Remove the inserted name from the after-output before comparing.
    after_filtered="$(printf '%s\n' "$after" | grep -vx 'new/middle' || true)"
    if [ "$after_filtered" != "$before" ]; then
        fail_msg "insertion changed fifth $d: before=[$before] after=[$after_filtered]"
    fi
done

# Reject D=5 and a non-numeric D with a non-zero exit.
if printf '%s\n' "$input" | bash "$script" 5 >/dev/null 2>&1; then
    fail_msg "D=5 should be rejected"
fi
if printf '%s\n' "$input" | bash "$script" x >/dev/null 2>&1; then
    fail_msg "non-numeric D should be rejected"
fi

# Tests for fifth_additions.sh: tags, cap, and skip rules.
add_script="$(cd "$(dirname "$0")" && pwd)/fifth_additions.sh"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT

# (a) Tags are collected, selected names are skipped, the rest are added.
printf 'sel/one\n' > "$tmp/selected"
printf 'sel/one\nnew/a\nnew/b\n' > "$tmp/whole"
: > "$tmp/s0"
out="$(bash "$add_script" "$tmp/selected" "$tmp/s0" "$tmp/whole" 'tag:fluid,tag:frames,tag:factory,new/a,new/b' 2>"$tmp/err")" || fail_msg "fifth_additions.sh (a) exited non-zero"
if [ "$out" != "$(printf 'new/a\nnew/b')" ]; then
    fail_msg "fifth_additions.sh (a) stdout was [$out], expected new/a and new/b"
fi
if ! grep -qF 'affected tags, not run in this fifth: tag:fluid, tag:frames, tag:factory' "$tmp/err"; then
    fail_msg "fifth_additions.sh (a) stderr missing tags line: $(cat "$tmp/err")"
fi

# (b) At most 30 eligible names are printed, with a cap note.
: > "$tmp/selected"; : > "$tmp/s0"
: > "$tmp/whole"
for i in $(seq 1 40); do printf 'gen/%s\n' "$i" >> "$tmp/whole"; done
affected=""
for i in $(seq 1 40); do [ -n "$affected" ] && affected="$affected,"; affected="$affected gen/$i"; done
out="$(bash "$add_script" "$tmp/selected" "$tmp/s0" "$tmp/whole" "$affected" 2>"$tmp/err")" || fail_msg "fifth_additions.sh (b) exited non-zero"
expected="$(for i in $(seq 1 30); do printf 'gen/%s\n' "$i"; done)"
if [ "$out" != "$expected" ]; then
    fail_msg "fifth_additions.sh (b) stdout was not gen/1..gen/30"
fi
if ! grep -q '10 left out' "$tmp/err"; then
    fail_msg "fifth_additions.sh (b) stderr missing '10 left out': $(cat "$tmp/err")"
fi

# (c) Selected, S0, and unknown names are skipped; only ok/one is added.
printf 'dup/one\n' > "$tmp/selected"
printf 's0/one\n' > "$tmp/s0"
printf 'dup/one\ns0/one\nok/one\n' > "$tmp/whole"
out="$(bash "$add_script" "$tmp/selected" "$tmp/s0" "$tmp/whole" 'dup/one,s0/one,unknown/one,ok/one' 2>"$tmp/err")" || fail_msg "fifth_additions.sh (c) exited non-zero"
if [ "$out" != "ok/one" ]; then
    fail_msg "fifth_additions.sh (c) stdout was [$out], expected ok/one"
fi

if [ "$fail" -ne 0 ]; then
    exit 1
fi
printf 'all tests passed\n'
exit 0
