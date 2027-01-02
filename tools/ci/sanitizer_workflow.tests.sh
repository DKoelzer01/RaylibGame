#!/usr/bin/env bash
# Asserts the sanitizer jobs in selfhosted.yml are split into a one-time
# build job and eight run-only parts (one of two cost-split halves per
# night), and that CI.md documents the split. Exit 0 = pass.
set -uo pipefail

cd "$(dirname "$0")/../.." || exit 1

fail=0
check() { # $1 = description, $2 = grep -F pattern, $3 = text
  if ! grep -Fq -- "$2" <<<"$3"; then
    echo "FAIL: $1 (missing: $2)" >&2
    fail=1
  fi
}
no_check() { # $1 = description, $2 = grep -F pattern, $3 = text
  if grep -Fq -- "$2" <<<"$3"; then
    echo "FAIL: $1 (unexpected: $2)" >&2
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
check "part timeout" "timeout-minutes: 60" "$shard_job"
check "artifact retention" "retention-days: 1" "$job"
check "needs" "needs: [plan, sanitizer-build]" "$job"
check "max-parallel" "max-parallel: 2" "$job"
check "matrix parts" "shard: [0, 1, 2, 3, 4, 5, 6, 7]" "$shard_job"
check "part env" 'SAN_PART: ${{ matrix.shard }}' "$shard_job"
check "parts env" "SAN_PARTS: '8'" "$shard_job"
check "half-for-date" "--half-for-date" "$shard_job"
check "plan run_date output" 'run_date: ${{ steps.plan.outputs.run_date }}' "$(cat .github/workflows/selfhosted.yml)"
check "half from plan run_date" 'needs.plan.outputs.run_date' "$shard_job"
no_check "no gh in sanitizer job" "gh api" "$shard_job"
check "cancelled NO VERDICT step" "always() && steps.run.outcome == 'cancelled'" "$shard_job"
check "NO VERDICT message" 'sanitizer: NO VERDICT half ${{ env.SAN_HALF }} part ${{ matrix.shard }}' "$shard_job"
no_check "no GTEST_TOTAL_SHARDS in sanitizer job" "GTEST_TOTAL_SHARDS" "$shard_job"
no_check "no GTEST_SHARD_INDEX in sanitizer job" "GTEST_SHARD_INDEX" "$shard_job"
no_check "no sanitizer_half input" "sanitizer_half" "$job"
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

if ! grep -Fq 'eight run-only' .github/CI.md; then
  echo "FAIL: CI.md does not mention eight run-only parts" >&2
  fail=1
fi
if ! grep -Fq 'half' .github/CI.md; then
  echo "FAIL: CI.md does not mention the cost-split half" >&2
  fail=1
fi

exit "$fail"
