#!/bin/bash
# (#1369) A game test that crashes or times out must count as FAIL in
# tools/regression.sh. Runs the planet set, headless only (H tests only, no
# tools/ scripts), against a fake EXE chosen by argument:
#   --test-gravity -> exit 139 (signal), --test-mantle -> exit 124 (timeout),
#   --test-precision -> exit 0 with no result line (no verdict),
#   --test-moon    -> prints an early bench PASS line, then a "bench: cap 600 s:" line, exit 0 (cut by the cap),
#   --test-net     -> prints a bench SKIP line, exit 0,
#   other --test-* -> prints a bench PASS line, exit 0; a run with no
#   --test- flag (a perf bench) exits 0 with no result line.
# Asserts the FAIL lines, the totals, and regression.sh's own exit code.
set -u
here="$(cd "$(dirname "$0")/.." && pwd)"
tmp="$(mktemp -d)"; trap 'rm -rf "$tmp"' EXIT
cat > "$tmp/fake.exe" <<'EOF'
#!/bin/bash
for a in "$@"; do case "$a" in
    --test-gravity) exit 139 ;;
    --test-mantle)  exit 124 ;;
    --test-moon)    echo "bench: fake moon -> PASS"; echo "bench: cap 600 s: test started: yes (600.0 s ago)"; exit 0 ;;
    --test-net)     echo "bench: fake net -> SKIP"; exit 0 ;;
    --test-precision) exit 0 ;;
    --test-*)       echo "bench: fake $a -> PASS"; exit 0 ;;
esac; done
exit "${FAKE_BENCH_RC:-0}"
EOF
chmod +x "$tmp/fake.exe"
EXE="$tmp/fake.exe" bash "$here/tools/regression.sh" planet --only headless > "$tmp/out" 2>&1
rc=$?
fail=0
check() { # description, grep pattern
    if grep -q -- "$2" "$tmp/out"; then echo "ok: $1"; else echo "NOT OK: $1 (missing: $2)"; fail=1; fi
}
check "crash counts as FAIL (exit 139)" '--test-gravity -> FAIL (exit 139)'
check "timeout counts as FAIL (exit 124)" '--test-mantle -> FAIL (exit 124)'
check "PASS line still counted" 'bench: fake moon -> PASS'
check "early PASS then cap counts as FAIL (time cap, not finished)" '--test-moon -> FAIL (time cap, not finished)'
check "SKIP line still counted" 'bench: fake net -> SKIP'
check "silent --test- run counts as FAIL (no verdict)" '--test-precision -> FAIL (no verdict)'
if grep -qE '=== regression \(planet --only headless\): [0-9]+ PASS, 4 FAIL, 1 SKIP' "$tmp/out"; then echo "ok: totals show 4 FAIL and 1 SKIP"; else echo "NOT OK: totals do not show 4 FAIL and 1 SKIP"; fail=1; fi
# The final FAIL dump repeats the live lines, so count distinct lines.
if [ "$(grep 'FAIL (exit' "$tmp/out" | sort -u | wc -l)" -eq 2 ]; then echo "ok: exactly 2 distinct exit FAIL lines"; else echo "NOT OK: expected exactly 2 distinct 'FAIL (exit' lines"; fail=1; fi
if [ "$rc" -ne 0 ]; then echo "ok: regression.sh exits non-zero"; else echo "NOT OK: regression.sh exited 0"; fail=1; fi
# Perf-only runs (--bench / --bench-walk / --bench-fly, no --test-) print numbers only by design: no verdict, no failure.
EXE="$tmp/fake.exe" bash "$here/tools/regression.sh" eroded --only local > "$tmp/out2" 2>&1; rc2=$?
if grep -q 'no verdict' "$tmp/out2"; then echo "NOT OK: a perf-only bench got a no verdict FAIL"; fail=1; else echo "ok: perf-only benches stay verdict-free"; fi
if [ "$rc2" -eq 0 ]; then echo "ok: eroded --only local exits 0"; else echo "NOT OK: eroded --only local exited $rc2"; fail=1; fi
FAKE_BENCH_RC=1 EXE="$tmp/fake.exe" bash "$here/tools/regression.sh" eroded --only local > "$tmp/out3" 2>&1; rc3=$?
if grep -q -- '--bench-walk -> FAIL (exit 1)' "$tmp/out3"; then echo "ok: silent perf bench exit 1 counts as FAIL"; else echo "NOT OK: missing --bench-walk -> FAIL (exit 1)"; fail=1; fi
if [ "$rc3" -ne 0 ]; then echo "ok: perf bench exit 1 makes regression.sh exit non-zero"; else echo "NOT OK: perf bench exit 1 exited 0"; fail=1; fi
exit "$fail"
