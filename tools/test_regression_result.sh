#!/bin/bash
# (#1369) A game test that crashes or times out must count as FAIL in
# tools/regression.sh. Runs the planet set, headless only (H tests only, no
# tools/ scripts), against a fake EXE chosen by argument:
#   --test-gravity -> exit 139 (signal), --test-mantle -> exit 124 (timeout),
#   --test-moon    -> prints a bench PASS line, exit 0; everything else
#   exits 0 with no result line (a perf bench without a verdict).
# Asserts the FAIL lines, the totals, and regression.sh's own exit code.
set -u
here="$(cd "$(dirname "$0")/.." && pwd)"
tmp="$(mktemp -d)"; trap 'rm -rf "$tmp"' EXIT
cat > "$tmp/fake.exe" <<'EOF'
#!/bin/bash
for a in "$@"; do case "$a" in
    --test-gravity) exit 139 ;;
    --test-mantle)  exit 124 ;;
    --test-moon)    echo "bench: fake moon -> PASS"; exit 0 ;;
esac; done
exit 0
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
check "totals show 1 PASS and 2 FAIL" '=== regression (planet --only headless): 1 PASS, 2 FAIL, 0 SKIP'
# The final FAIL dump repeats the live lines, so count distinct lines.
if [ "$(grep 'FAIL (exit' "$tmp/out" | sort -u | wc -l)" -eq 2 ]; then echo "ok: exactly 2 distinct exit FAIL lines"; else echo "NOT OK: expected exactly 2 distinct 'FAIL (exit' lines"; fail=1; fi
if [ "$rc" -ne 0 ]; then echo "ok: regression.sh exits non-zero"; else echo "NOT OK: regression.sh exited 0"; fail=1; fi
exit "$fail"
