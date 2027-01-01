#!/usr/bin/env bash
# Asserts the sanitizer jobs in selfhosted.yml are split into a one-time
# build job and four run-only GoogleTest shards, and that CI.md documents
# the split. Exit 0 = pass.
set -uo pipefail

cd "$(dirname "$0")/../.." || exit 1

fail=0
check() { # $1 = description, $2 = grep -F pattern, $3 = text
  if ! grep -Fq -- "$2" <<<"$3"; then
    echo "FAIL: $1 (missing: $2)" >&2
    fail=1
  fi
}

# Extract the sanitizer jobs (from `  sanitizer-build:` to end of file).
job="$(awk '/^  sanitizer-build:/ {found=1} found' .github/workflows/selfhosted.yml)"
build_job="$(awk '/^  sanitizer-build:/ {found=1} /^  sanitizer:/ {found=0} found' .github/workflows/selfhosted.yml)"
shard_job="$(awk '/^  sanitizer:/ {found=1} found' .github/workflows/selfhosted.yml)"
if [[ -z "$job" ]]; then
  echo "FAIL: sanitizer-build job not found" >&2
  exit 1
fi

check "build-only" "--build-only" "$job"
check "upload-artifact" "actions/upload-artifact@cf430e030ddbb5b0abf93d22962f4752f3646cd9 # v7.0.2" "$job"
check "artifact name" 'name: game-tests-san-${{ needs.plan.outputs.sha }}' "$job"
check "build timeout" "timeout-minutes: 120" "$build_job"
check "shard timeout" "timeout-minutes: 90" "$shard_job"
check "artifact retention" "retention-days: 1" "$job"
check "needs" "needs: [plan, sanitizer-build]" "$job"
check "max-parallel" "max-parallel: 2" "$job"
check "matrix shards" "shard: [0, 1, 2, 3]" "$job"
check "total shards env" "GTEST_TOTAL_SHARDS: '4'" "$job"
check "shard index env" 'GTEST_SHARD_INDEX: ${{ matrix.shard }}' "$job"
check "run-only" "--run-only" "$job"
check "download-artifact" "actions/download-artifact@9000827ccba6bdab643e8b6fd33ac0654aef8333 # v8.0.2" "$job"
check "restore executable bit" "chmod +x build/ci-san/bin/game_tests_san" "$job"
check "fail-fast off" "fail-fast: false" "$job"
check "runs-on" "runs-on: [self-hosted, linux, raylibgame-linux, cpu]" "$job"

count="$(grep -Foc 'sanitizer_run.sh' <<<"$job" || true)"
if [[ "$count" != "2" ]]; then
  echo "FAIL: expected exactly two sanitizer_run.sh invocations, found $count" >&2
  fail=1
fi

if ! grep -Fq 'four run-only' .github/CI.md; then
  echo "FAIL: CI.md does not mention four run-only shards" >&2
  fail=1
fi

exit "$fail"
