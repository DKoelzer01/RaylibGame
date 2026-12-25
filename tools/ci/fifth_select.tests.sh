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

if [ "$fail" -ne 0 ]; then
    exit 1
fi
printf 'all tests passed\n'
exit 0
