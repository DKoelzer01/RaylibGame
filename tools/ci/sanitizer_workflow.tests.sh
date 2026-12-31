#!/usr/bin/env bash
# Asserts the sanitizer job in selfhosted.yml is split into two GoogleTest
# shards and that CI.md documents the split. Exit 0 = pass.
set -uo pipefail

cd "$(dirname "$0")/../.." || exit 1

fail=0
check() { # $1 = description, $2 = grep -F pattern, $3 = text
  if ! grep -Fq -- "$2" <<<"$3"; then
    echo "FAIL: $1 (missing: $2)" >&2
    fail=1
  fi
}

# Extract the sanitizer job (from `  sanitizer:` to end of file).
job="$(awk '/^  sanitizer:/ {found=1} found' .github/workflows/selfhosted.yml)"
if [[ -z "$job" ]]; then
  echo "FAIL: sanitizer job not found" >&2
  exit 1
fi

check "fail-fast off" "fail-fast: false" "$job"
check "matrix shards" "shard: [0, 1]" "$job"
check "timeout" "timeout-minutes: 90" "$job"
check "schedule-only if" "if: \${{ github.event_name == 'schedule' && !cancelled() && needs.plan.result == 'success' && needs.plan.outputs.skip != 'true' && needs.plan.outputs.sha != '' }}" "$job"
check "runs-on" "runs-on: [self-hosted, linux, raylibgame-linux, cpu]" "$job"
check "total shards env" "GTEST_TOTAL_SHARDS: '2'" "$job"
check "shard index env" 'GTEST_SHARD_INDEX: ${{ matrix.shard }}' "$job"

count="$(grep -Foc 'sanitizer_run.sh' <<<"$job" || true)"
if [[ "$count" != "1" ]]; then
  echo "FAIL: expected exactly one sanitizer_run.sh invocation, found $count" >&2
  fail=1
fi

if ! grep -Fq 'two matrix shards' .github/CI.md; then
  echo "FAIL: CI.md does not mention two matrix shards" >&2
  fail=1
fi

exit "$fail"
