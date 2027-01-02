#!/bin/bash
# Tests for tools/ci/sanitizer_run.sh sharding: one invocation runs one
# GoogleTest shard, only shard 0 re-runs the child-process tests, and an
# out-of-range shard is rejected before any cmake call.
#   bash tools/ci/sanitizer_run.tests.sh      exit 0 = every case behaved
root=$(cd "$(dirname "$0")/../.." && pwd)
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
fail=0

# Stub cmake: on --build, create the fake game_tests_san binary that records
# the shard env and its arguments, then exits 0.
mkdir -p "$tmp/bin"
cat > "$tmp/bin/cmake" <<'EOF'
#!/bin/bash
for arg in "$@"; do
  if [ "$arg" = "--build" ]; then
    build_dir=""
    prev=""
    for a in "$@"; do
      if [ "$prev" = "--build" ]; then build_dir=$a; fi
      prev=$a
    done
    mkdir -p "$build_dir/bin"
    cat > "$build_dir/bin/game_tests_san" <<'FAKE'
#!/bin/bash
for a in "$@"; do case "$a" in --gtest_shard_index*|--gtest_total_shards*) echo "unknown flag: $a" >&2; exit 1;; esac; done
case " $* " in *--gtest_list_tests*)
  printf 'FakeSuite.\n  One\n  Two\n'
  exit 0
  ;;
esac
echo "TOTAL=$GTEST_TOTAL_SHARDS INDEX=$GTEST_SHARD_INDEX args:$*" >> "$FAKE_LOG"
exit 0
FAKE
    chmod +x "$build_dir/bin/game_tests_san"
  fi
done
exit 0
EOF
chmod +x "$tmp/bin/cmake"

# Run the real script from a fresh temp cwd; OUT and (optionally) the shard
# env are unset. Sets case_dir, case_log, case_fake and case_rc.
run_case() { local total=$1 index=$2 extra=${3:-}
  case_dir=$(mktemp -d "$tmp/case.XXXXXX")
  case_log="$case_dir/sanitizer.log"
  case_fake="$case_dir/fake.log"
  : > "$case_fake"
  local -a env_args=(-i "PATH=$tmp/bin:$PATH" "HOME=$case_dir"
    "SAN_BUILD_DIR=build" "SAN_LOG=$case_log" "FAKE_LOG=$case_fake")
  if [ -n "$total" ]; then
    env_args+=("GTEST_TOTAL_SHARDS=$total" "GTEST_SHARD_INDEX=$index")
  fi
  (cd "$case_dir" && env "${env_args[@]}" bash "$root/tools/ci/sanitizer_run.sh" $extra >"$case_dir/stdout.log" 2>&1)
  case_rc=$?
}

check() { local name=$1 cond=$2
  if eval "$cond"; then echo "ok   $name"; else echo "FAIL $name"; fail=1; fi; }
count() { grep -c . "$case_fake" 2>/dev/null || true; }

# (1) Shard 0 of 2: main run env 2/0, child-process re-run unsharded env 1/0
# (so every child-process test re-runs, not just one GoogleTest shard of them).
run_case 2 0
check "shard 0 of 2: exit 0" '[ "$case_rc" -eq 0 ]'
check "shard 0 of 2: 2 invocations" '[ "$(count)" -eq 2 ]'
check "shard 0 of 2: main env 2/0, re-run env 1/0" '[ "$(grep -c "^TOTAL=2 INDEX=0 " "$case_fake")" -eq 1 ] && [ "$(grep -c "^TOTAL=1 INDEX=0 " "$case_fake")" -eq 1 ]'
check "shard 0 of 2: second filter has DeathTest" 'grep -q "^TOTAL=1 INDEX=0 .*--gtest_filter=.*\*DeathTest\.\*" "$case_fake" && [ "$(grep -n "DeathTest" "$case_fake" | cut -d: -f1)" = 2 ]'
# (2) Shard 1 of 2: one invocation, env 2/1, filter "*".
run_case 2 1
check "shard 1 of 2: exit 0" '[ "$case_rc" -eq 0 ]'
check "shard 1 of 2: exactly 1 invocation" '[ "$(count)" -eq 1 ]'
check "shard 1 of 2: env 2/1, filter=*" 'grep -qx "TOTAL=2 INDEX=1 args:--gtest_filter=\*" "$case_fake"'

# (5) Timing/count lines: build/tests start+end, count from --gtest_list_tests, no --gtest_brief.
run_case 2 1
check "timing: build/tests start and end" 'grep -q "^sanitizer: build start " "$case_dir/stdout.log" && grep -q "^sanitizer: build end " "$case_dir/stdout.log" && grep -q "^sanitizer: tests start " "$case_dir/stdout.log" && grep -q "^sanitizer: tests end " "$case_dir/stdout.log"'
check "timing: shard test count" 'grep -qx "sanitizer: shard 1 of 2: 2 test(s) in the suite before sharding" "$case_dir/stdout.log"'
check "timing: no --gtest_brief in invocations" '! grep -q -- "--gtest_brief" "$case_fake"'

# (3) No env: defaults to one shard, main run plus child-process re-run.
run_case "" ""
check "no env: exit 0" '[ "$case_rc" -eq 0 ]'
check "no env: 2 invocations" '[ "$(count)" -eq 2 ]'
check "no env: both env 1/0" '[ "$(grep -c "^TOTAL=1 INDEX=0 " "$case_fake")" -eq 2 ]'

# (4) Index 2 of 2: rejected before any cmake call, so no binary runs.
run_case 2 2
check "index 2 of 2: non-zero exit" '[ "$case_rc" -ne 0 ]'
check "index 2 of 2: 0 invocations" '[ ! -s "$case_fake" ]'

# Build-only: builds, exits 0, never runs the binary.
run_case 4 0 --build-only
check "build-only: exit 0" '[ "$case_rc" -eq 0 ]'
check "build-only: 0 invocations" '[ ! -s "$case_fake" ]'
check "build-only: build start/end, no tests start" 'grep -q "^sanitizer: build start " "$case_dir/stdout.log" && grep -q "^sanitizer: build end " "$case_dir/stdout.log" && ! grep -q "^sanitizer: tests start " "$case_dir/stdout.log"'

# Helper to pre-create the fake binary the cmake stub would have made.
make_fake_binary() {
  mkdir -p "$case_dir/build/bin"
  cat > "$case_dir/build/bin/game_tests_san" <<'FAKE'
#!/bin/bash
for a in "$@"; do case "$a" in --gtest_shard_index*|--gtest_total_shards*) echo "unknown flag: $a" >&2; exit 1;; esac; done
case " $* " in *--gtest_list_tests*)
  printf 'FakeSuite.\n  One\n  Two\n'
  exit 0
  ;;
esac
echo "TOTAL=$GTEST_TOTAL_SHARDS INDEX=$GTEST_SHARD_INDEX args:$*" >> "$FAKE_LOG"
exit 0
FAKE
  chmod +x "$case_dir/build/bin/game_tests_san"
}

# Run-only with a pre-built binary: no cmake call, one invocation for shard 3 of 4.
run_case 4 3 --run-only || true
make_fake_binary
(cd "$case_dir" && env -i "PATH=$tmp/bin:$PATH" "HOME=$case_dir" "SAN_BUILD_DIR=build" "SAN_LOG=$case_log" "FAKE_LOG=$case_fake" "GTEST_TOTAL_SHARDS=4" "GTEST_SHARD_INDEX=3" bash "$root/tools/ci/sanitizer_run.sh" --run-only >"$case_dir/stdout.log" 2>&1)
case_rc=$?
check "run-only: exit 0" '[ "$case_rc" -eq 0 ]'
check "run-only: exactly 1 invocation with TOTAL=4 INDEX=3" '[ "$(count)" -eq 1 ] && grep -q "^TOTAL=4 INDEX=3 " "$case_fake"'
check "run-only: no cmake call (no build start)" '! grep -q "^sanitizer: build start " "$case_dir/stdout.log"'

# Run-only without a binary: non-zero exit, 0 invocations.
run_case 4 3 --run-only
check "run-only missing binary: non-zero exit" '[ "$case_rc" -ne 0 ]'
check "run-only missing binary: 0 invocations" '[ ! -s "$case_fake" ]'

exit $fail
