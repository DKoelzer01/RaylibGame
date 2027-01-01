#!/usr/bin/env bash
# package exposes its build step's outcome; self-building jobs gate on it, passed does not.
set -uo pipefail
cd "$(dirname "$0")/../.." || exit 1
fail=0
check() { if ! grep -Fq -- "$2" <<<"$3"; then echo "FAIL: $1 (missing: $2)" >&2; fail=1; fi; }
wf="$(cat .github/workflows/selfhosted.yml)"
check "package build output" '      build: ${{ steps.build.outcome }}' "$wf"
n="$(grep -Foc 'needs.package.outputs.build' <<<"$wf")"
[ "$n" -eq 5 ] || { echo "FAIL: expected 5 build-output gates, found $n" >&2; fail=1; }
n="$(grep -Foc "needs.package.result == 'success'" <<<"$wf")"
[ "$n" -eq 2 ] || { echo "FAIL: expected 2 package-result gates (passed only), found $n" >&2; fail=1; }
exit $fail
