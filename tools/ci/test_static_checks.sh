#!/bin/bash
# (#3213) Text tests for tools/ci/static_checks.sh check 20; exit 0 = all held.
root=$(cd "$(dirname "$0")/../.." && pwd)
sc="$root/tools/ci/static_checks.sh"
fail=0
want() {
    if printf '%s\n' "$2" | grep -qF "$3"; then echo "ok   $1"; else echo "FAIL $1: missing '$3'"; fail=1; fi
}
blk=$(awk '/^# ---- 20\./{f=1} f{print} f&&/^sum ""/{exit}' "$sc")
want "check-20 block exists" "$blk" "# ---- 20."
want "bundle test runs" "$blk" "test_bundle_llm_pack.sh"
want "build-pack test runs" "$blk" "test_build_pack.sh"
want "fetch test runs" "$blk" "test_fetch_weights.sh"
want "gated by STATIC_SKIP_SELFTESTS" "$blk" "STATIC_SKIP_SELFTESTS"
want "nonzero rc adds an error" "$blk" 'errors=$((errors + 1))'
want "FAIL lines annotated ::error" "$blk" "::error file=tools"
want "summary line" "$blk" "check 20"
want "header names 20." "$(cat "$sc")" "#  20."
exit $fail
