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
  if [ "${SAN_PARAM_FAIL:-}" = "1" ]; then printf 'FakeSuite/0.  # TypeParam = int\n  Two\n'
  elif [ "${SAN_STRAY:-}" = "1" ]; then printf 'a.b: stray stdout\nFakeSuite.\n  One\n  Two\n'
  elif [ "${SAN_PARAM:-}" = "1" ]; then printf 'Inst/FakeSuite.\n  One\nFakeSuite/0.  # TypeParam = int\n  Two\n'
  elif [ "${SAN_EMPTY:-}" = "1" ]; then printf 'FakeSuite.\n'
  elif [ "${SAN_PARTIAL:-}" = "1" ]; then printf 'FakeSuite.\n  One\n  Two\n  Three\n'
  elif [ "${SAN_DISABLED:-}" = "1" ]; then printf 'FakeSuite.\n  One\n  DISABLED_Three\n  Two\n'; else printf 'FakeSuite.\n  One\n  Two\n'; fi
  exit 0
  ;;
esac
if [ "${SAN_PARAM_FAIL:-}" = "1" ]; then
  echo "args:$*" >> "$FAKE_LOG"
  filt=""; for a in "$@"; do case "$a" in --gtest_filter=*) filt="${a#--gtest_filter=}";; esac; done
  case ":$filt:" in *":FakeSuite/0.Two:"*) printf '[ RUN      ] FakeSuite/0.Two\n[  FAILED  ] FakeSuite/0.Two, where TypeParam = int\n[==========] 1 test ran.\n[  FAILED  ] 1 test, listed below:\n[  FAILED  ] FakeSuite/0.Two, where TypeParam = int\n'; exit 1;; esac
  printf '[==========] 0 tests ran.\n'; exit 0
fi
if [ "${SAN_EMPTY:-}" = "1" ]; then printf '[==========] 0 tests ran.\n'; exit 0; fi
if [ "${SAN_STRAY:-}" = "1" ]; then
  echo "args:$*" >> "$FAKE_LOG"
  filt=""; for a in "$@"; do case "$a" in --gtest_filter=*) filt="${a#--gtest_filter=}";; esac; done
  ran=0
  case ":$filt:" in *":FakeSuite.One:"*) printf '[ RUN      ] FakeSuite.One\n[       OK ] FakeSuite.One\n'; ran=$((ran + 1));; esac
  case ":$filt:" in *":FakeSuite.Two:"*) printf '[ RUN      ] FakeSuite.Two\n[       OK ] FakeSuite.Two\n'; ran=$((ran + 1));; esac
  printf '[==========] %d tests ran.\n' "$ran"; exit 0
fi
if [ "${SAN_PARAM:-}" = "1" ]; then
  echo "args:$*" >> "$FAKE_LOG"
  filt=""; for a in "$@"; do case "$a" in --gtest_filter=*) filt="${a#--gtest_filter=}";; esac; done
  ran=0
  case ":$filt:" in *":Inst/FakeSuite.One:"*) printf '[ RUN      ] Inst/FakeSuite.One\n[       OK ] Inst/FakeSuite.One\n'; ran=$((ran + 1));; esac
  case ":$filt:" in *":FakeSuite/0.Two:"*) printf '[ RUN      ] FakeSuite/0.Two\n[       OK ] FakeSuite/0.Two\n'; ran=$((ran + 1));; esac
  printf '[==========] %d tests ran.\n' "$ran"; exit 0
fi
if [ "${SAN_PARTIAL:-}" = "1" ]; then printf '[ RUN      ] FakeSuite.One\n[       OK ] FakeSuite.One\n[==========] 2 tests ran.\n'; exit 0; fi
echo "TOTAL=$GTEST_TOTAL_SHARDS INDEX=$GTEST_SHARD_INDEX args:$*" >> "$FAKE_LOG"
if [ "${SAN_SLOW:-}" = "1" ]; then sleep 5; fi
if [ "${SAN_ABORT:-}" = "1" ]; then echo "==ERROR: AddressSanitizer: heap-buffer-overflow"; exit 1; fi
if [ "${SAN_DUP_FAIL:-}" = "1" ]; then printf '[ RUN      ] FakeSuite.One\n[  FAILED  ] FakeSuite.One\n[==========] 1 test ran.\n[  FAILED  ] 1 test, listed below:\n[  FAILED  ] FakeSuite.One\n'; exit 1; fi
if [ "${SAN_SKIP:-}" = "1" ]; then printf '[ RUN      ] FakeSuite.One\n[  SKIPPED ] FakeSuite.One\n[==========] 1 test ran.\n'; exit 0; fi
if [ "${SAN_DISABLED:-}" = "1" ]; then printf '[       OK ] FakeSuite.One\n[       OK ] FakeSuite.Two\n[==========] 2 tests ran.\n'; exit 0; fi
printf '[ RUN      ] FakeSuite.One\n[       OK ] FakeSuite.One\n[==========] 2 tests ran.\n'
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
# $3 is a space-separated string of extra env assignments, e.g. "SAN_HALF=0".
run_case() { local total=$1 index=$2 extra_env=${3:-} extra=${4:-}
  case_dir=$(mktemp -d "$tmp/case.XXXXXX")
  case_log="$case_dir/sanitizer.log"
  case_fake="$case_dir/fake.log"
  : > "$case_fake"
  local -a env_args=(-i "PATH=$tmp/bin:$PATH" "HOME=$case_dir"
    "SAN_BUILD_DIR=build" "SAN_LOG=$case_log" "FAKE_LOG=$case_fake")
  if [ -n "$total" ]; then
    env_args+=("GTEST_TOTAL_SHARDS=$total" "GTEST_SHARD_INDEX=$index")
  fi
  if [ -n "$extra_env" ]; then
    local kv
    for kv in $extra_env; do env_args+=("$kv"); done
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
run_case 4 0 "" --build-only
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
  if [ "${SAN_PARAM_FAIL:-}" = "1" ]; then printf 'FakeSuite/0.  # TypeParam = int\n  Two\n'
  elif [ "${SAN_STRAY:-}" = "1" ]; then printf 'a.b: stray stdout\nFakeSuite.\n  One\n  Two\n'
  elif [ "${SAN_PARAM:-}" = "1" ]; then printf 'Inst/FakeSuite.\n  One\nFakeSuite/0.  # TypeParam = int\n  Two\n'
  elif [ "${SAN_EMPTY:-}" = "1" ]; then printf 'FakeSuite.\n'
  elif [ "${SAN_PARTIAL:-}" = "1" ]; then printf 'FakeSuite.\n  One\n  Two\n  Three\n'
  elif [ "${SAN_DISABLED:-}" = "1" ]; then printf 'FakeSuite.\n  One\n  DISABLED_Three\n  Two\n'; else printf 'FakeSuite.\n  One\n  Two\n'; fi
  exit 0
  ;;
esac
if [ "${SAN_PARAM_FAIL:-}" = "1" ]; then
  echo "args:$*" >> "$FAKE_LOG"
  filt=""; for a in "$@"; do case "$a" in --gtest_filter=*) filt="${a#--gtest_filter=}";; esac; done
  case ":$filt:" in *":FakeSuite/0.Two:"*) printf '[ RUN      ] FakeSuite/0.Two\n[  FAILED  ] FakeSuite/0.Two, where TypeParam = int\n[==========] 1 test ran.\n[  FAILED  ] 1 test, listed below:\n[  FAILED  ] FakeSuite/0.Two, where TypeParam = int\n'; exit 1;; esac
  printf '[==========] 0 tests ran.\n'; exit 0
fi
if [ "${SAN_EMPTY:-}" = "1" ]; then printf '[==========] 0 tests ran.\n'; exit 0; fi
if [ "${SAN_STRAY:-}" = "1" ]; then
  echo "args:$*" >> "$FAKE_LOG"
  filt=""; for a in "$@"; do case "$a" in --gtest_filter=*) filt="${a#--gtest_filter=}";; esac; done
  ran=0
  case ":$filt:" in *":FakeSuite.One:"*) printf '[ RUN      ] FakeSuite.One\n[       OK ] FakeSuite.One\n'; ran=$((ran + 1));; esac
  case ":$filt:" in *":FakeSuite.Two:"*) printf '[ RUN      ] FakeSuite.Two\n[       OK ] FakeSuite.Two\n'; ran=$((ran + 1));; esac
  printf '[==========] %d tests ran.\n' "$ran"; exit 0
fi
if [ "${SAN_PARAM:-}" = "1" ]; then
  echo "args:$*" >> "$FAKE_LOG"
  filt=""; for a in "$@"; do case "$a" in --gtest_filter=*) filt="${a#--gtest_filter=}";; esac; done
  ran=0
  case ":$filt:" in *":Inst/FakeSuite.One:"*) printf '[ RUN      ] Inst/FakeSuite.One\n[       OK ] Inst/FakeSuite.One\n'; ran=$((ran + 1));; esac
  case ":$filt:" in *":FakeSuite/0.Two:"*) printf '[ RUN      ] FakeSuite/0.Two\n[       OK ] FakeSuite/0.Two\n'; ran=$((ran + 1));; esac
  printf '[==========] %d tests ran.\n' "$ran"; exit 0
fi
if [ "${SAN_PARTIAL:-}" = "1" ]; then printf '[ RUN      ] FakeSuite.One\n[       OK ] FakeSuite.One\n[==========] 2 tests ran.\n'; exit 0; fi
echo "TOTAL=$GTEST_TOTAL_SHARDS INDEX=$GTEST_SHARD_INDEX args:$*" >> "$FAKE_LOG"
if [ "${SAN_SLOW:-}" = "1" ]; then sleep 5; fi
if [ "${SAN_ABORT:-}" = "1" ]; then echo "==ERROR: AddressSanitizer: heap-buffer-overflow"; exit 1; fi
if [ "${SAN_DUP_FAIL:-}" = "1" ]; then printf '[ RUN      ] FakeSuite.One\n[  FAILED  ] FakeSuite.One\n[==========] 1 test ran.\n[  FAILED  ] 1 test, listed below:\n[  FAILED  ] FakeSuite.One\n'; exit 1; fi
if [ "${SAN_SKIP:-}" = "1" ]; then printf '[ RUN      ] FakeSuite.One\n[  SKIPPED ] FakeSuite.One\n[==========] 1 test ran.\n'; exit 0; fi
if [ "${SAN_DISABLED:-}" = "1" ]; then printf '[       OK ] FakeSuite.One\n[       OK ] FakeSuite.Two\n[==========] 2 tests ran.\n'; exit 0; fi
printf '[ RUN      ] FakeSuite.One\n[       OK ] FakeSuite.One\n[==========] 2 tests ran.\n'
exit 0
FAKE
  chmod +x "$case_dir/build/bin/game_tests_san"
}

# Run-only with a pre-built binary: no cmake call, one invocation for shard 3 of 4.
run_case 4 3 "" --run-only || true
make_fake_binary
(cd "$case_dir" && env -i "PATH=$tmp/bin:$PATH" "HOME=$case_dir" "SAN_BUILD_DIR=build" "SAN_LOG=$case_log" "FAKE_LOG=$case_fake" "GTEST_TOTAL_SHARDS=4" "GTEST_SHARD_INDEX=3" bash "$root/tools/ci/sanitizer_run.sh" --run-only >"$case_dir/stdout.log" 2>&1)
case_rc=$?
check "run-only: exit 0" '[ "$case_rc" -eq 0 ]'
check "run-only: exactly 1 invocation with TOTAL=4 INDEX=3" '[ "$(count)" -eq 1 ] && grep -q "^TOTAL=4 INDEX=3 " "$case_fake"'
check "run-only: no cmake call (no build start)" '! grep -q "^sanitizer: build start " "$case_dir/stdout.log"'

# Run-only without a binary: non-zero exit, 0 invocations.
run_case 4 3 "" --run-only
check "run-only missing binary: non-zero exit" '[ "$case_rc" -ne 0 ]'
check "run-only missing binary: 0 invocations" '[ ! -s "$case_fake" ]'

# Half mode: half 0 part 0 of 9 with the real split script; the 2-test list
# gives this part one test, so the run is a single named test, not "*".
run_case "" "" "SAN_HALF=0 SAN_PART=0 SAN_PARTS=9"
check "half 0 part 0 of 9: exit 0" '[ "$case_rc" -eq 0 ]'
check "half 0 part 0 of 9: half line" 'grep -qx "sanitizer: half 0 of 2, part 0 of 9" "$case_dir/stdout.log"'
check "half 0 part 0 of 9: 1 test(s) line" 'grep -qx "sanitizer: half 0 part 0: 1 test(s)" "$case_dir/stdout.log"'
check "half 0 part 0 of 9: done 1 of 1" 'grep -q "sanitizer: done 1 of 1 (half 0 part 0)" "$case_dir/stdout.log"'
check "half 0 part 0 of 9: main invocation filter is a single name" 'grep -qE -- "--gtest_filter=FakeSuite\.(One|Two)( |$)" "$case_fake" && ! head -1 "$case_fake" | grep -q -- "--gtest_filter=\*"'

# Half mode cut off by the inner timeout: NO VERDICT, non-zero exit.
run_case "" "" "SAN_HALF=0 SAN_PART=0 SAN_PARTS=9 SAN_INNER_TIMEOUT=1 SAN_SLOW=1"
check "half inner timeout: non-zero exit" '[ "$case_rc" -ne 0 ]'
check "half inner timeout: NO VERDICT did not run" 'grep -q "sanitizer: NO VERDICT half 0 part 0: ran 0 of 1, 1 did not run" "$case_dir/stdout.log"'

# Half mode sanitizer abort: FAIL, not NO VERDICT.
run_case "" "" "SAN_HALF=0 SAN_PART=0 SAN_PARTS=9 SAN_ABORT=1"
check "half abort: non-zero exit" '[ "$case_rc" -ne 0 ]'
check "half abort: FAIL line" 'grep -q "sanitizer: FAIL half 0 part 0: 0 of 1 completed" "$case_dir/stdout.log"'
check "half abort: no NO VERDICT" '! grep -q "NO VERDICT" "$case_dir/stdout.log"'

# Half mode duplicate FAILED: inline + summary count once.
run_case "" "" "SAN_HALF=0 SAN_PART=0 SAN_PARTS=9 SAN_DUP_FAIL=1"
check "half dup-fail: non-zero exit" '[ "$case_rc" -ne 0 ]'
check "half dup-fail: FAIL 1 of 1" 'grep -q "sanitizer: FAIL half 0 part 0: 1 of 1 completed" "$case_dir/stdout.log"'

# Half mode SKIPPED counts as done.
run_case "" "" "SAN_HALF=0 SAN_PART=0 SAN_PARTS=9 SAN_SKIP=1"
check "half skip: exit 0" '[ "$case_rc" -eq 0 ]'
check "half skip: done 1 of 1" 'grep -q "sanitizer: done 1 of 1 (half 0 part 0)" "$case_dir/stdout.log"'

# Half mode exit 0 but only 1 of 2 done (partial fake): NO VERDICT, non-zero.
run_case "" "" "SAN_HALF=0 SAN_PART=0 SAN_PARTS=1 SAN_PARTIAL=1"
check "half partial: non-zero exit" '[ "$case_rc" -ne 0 ]'
check "half partial: 3 test(s) line" 'grep -qx "sanitizer: half 0 part 0: 3 test(s)" "$case_dir/stdout.log"'
check "half partial: NO VERDICT ran 1 of 3" 'grep -q "sanitizer: NO VERDICT half 0 part 0: ran 1 of 3, 2 did not run" "$case_dir/stdout.log"'
check "half partial: no done line" '! grep -q "sanitizer: done 1 of 3" "$case_dir/stdout.log"'

# Half mode empty list (0 of 0): NO VERDICT, non-zero.
run_case "" "" "SAN_HALF=0 SAN_PART=0 SAN_PARTS=1 SAN_EMPTY=1"
check "half empty: non-zero exit" '[ "$case_rc" -ne 0 ]'
check "half empty: NO VERDICT ran 0 of 0" 'grep -q "sanitizer: NO VERDICT half 0 part 0: ran 0 of 0, 0 did not run" "$case_dir/stdout.log"'

# Half mode parameterised suites with '/' in suite and test names: both
# halves together must run each slash name once, done == count in each
# non-empty half (an empty half prints NO VERDICT ran 0 of 0).
param_ok=1; total_done=0; : > "$tmp/param_filters.txt"
for h in 0 1; do
  run_case "" "" "SAN_HALF=$h SAN_PART=0 SAN_PARTS=1 SAN_PARAM=1"
  if grep -qx "sanitizer: half $h part 0: 0 test(s)" "$case_dir/stdout.log"; then
    [ "$case_rc" -ne 0 ] || param_ok=0
    grep -q "sanitizer: NO VERDICT half $h part 0: ran 0 of 0, 0 did not run" "$case_dir/stdout.log" || param_ok=0
  else
    [ "$case_rc" -eq 0 ] || param_ok=0
    d=$(sed -n 's/.*sanitizer: done \([0-9]*\) of \([0-9]*\).*/\1 \2/p' "$case_dir/stdout.log")
    [ -n "$d" ] && [ "${d%% *}" = "${d##* }" ] && [ "${d%% *}" -ge 1 ] || param_ok=0
    total_done=$((total_done + ${d%% *}))
  fi
  cat "$case_fake" >> "$tmp/param_filters.txt"
done
[ "$total_done" -eq 2 ] || param_ok=0
[ "$(grep -c 'Inst/FakeSuite.One' "$tmp/param_filters.txt")" -eq 1 ] || param_ok=0
[ "$(grep -c 'FakeSuite/0.Two' "$tmp/param_filters.txt")" -eq 1 ] || param_ok=0
check "half param: both slash suites run once, done matches count" '[ "$param_ok" -eq 1 ]'

# Half mode DISABLED_ listed but never counted.
run_case "" "" "SAN_HALF=0 SAN_PART=0 SAN_PARTS=1 SAN_DISABLED=1"
check "half disabled: exit 0" '[ "$case_rc" -eq 0 ]'
check "half disabled: 2 test(s)" 'grep -qx "sanitizer: half 0 part 0: 2 test(s)" "$case_dir/stdout.log"'
check "half disabled: done 2 of 2" 'grep -q "sanitizer: done 2 of 2 (half 0 part 0)" "$case_dir/stdout.log"'

param_fail_ok=1; : > "$tmp/param_fail_filters.txt"
for h in 0 1; do
  run_case "" "" "SAN_HALF=$h SAN_PART=0 SAN_PARTS=1 SAN_PARAM_FAIL=1"
  cat "$case_fake" >> "$tmp/param_fail_filters.txt"
  if grep -qx "sanitizer: half $h part 0: 0 test(s)" "$case_dir/stdout.log"; then
    [ "$case_rc" -ne 0 ] || param_fail_ok=0
    grep -q "sanitizer: NO VERDICT half $h part 0: ran 0 of 0, 0 did not run" "$case_dir/stdout.log" || param_fail_ok=0
  else
    [ "$case_rc" -ne 0 ] || param_fail_ok=0
    grep -q "sanitizer: FAIL half $h part 0: 1 of 1 completed" "$case_dir/stdout.log" || param_fail_ok=0
  fi
done
[ "$(grep -c 'FakeSuite/0.Two' "$tmp/param_fail_filters.txt")" -eq 1 ] || param_fail_ok=0
check "half param-fail: comma FAILED counted" '[ "$param_fail_ok" -eq 1 ]'

stray_ok=1; total_done=0; : > "$tmp/stray_filters.txt"
for h in 0 1; do
  run_case "" "" "SAN_HALF=$h SAN_PART=0 SAN_PARTS=1 SAN_STRAY=1"
  cat "$case_fake" >> "$tmp/stray_filters.txt"
  if grep -qx "sanitizer: half $h part 0: 0 test(s)" "$case_dir/stdout.log"; then
    [ "$case_rc" -ne 0 ] || stray_ok=0
    grep -q "sanitizer: NO VERDICT half $h part 0: ran 0 of 0, 0 did not run" "$case_dir/stdout.log" || stray_ok=0
  else
    [ "$case_rc" -eq 0 ] || stray_ok=0
    d=$(sed -n 's/.*sanitizer: done \([0-9]*\) of \([0-9]*\).*/\1 \2/p' "$case_dir/stdout.log")
    [ -n "$d" ] && [ "${d%% *}" = "${d##* }" ] && [ "${d%% *}" -ge 1 ] || stray_ok=0
    total_done=$((total_done + ${d%% *}))
  fi
done
[ "$total_done" -eq 2 ] || stray_ok=0
[ "$(grep -c 'FakeSuite.One' "$tmp/stray_filters.txt")" -eq 1 ] || stray_ok=0
[ "$(grep -c 'FakeSuite.Two' "$tmp/stray_filters.txt")" -eq 1 ] || stray_ok=0
check "half stray: 'a.b:' not a suite" '[ "$stray_ok" -eq 1 ]'

exit $fail
