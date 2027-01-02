#!/bin/bash
# (#7036) The null-GL shard is capped by `timeout` (NOGL_TIMEOUT, default 930s): a hung scenario reports
# how many verdicts landed and which one was still running, instead of burning the step cap silently.
set -uo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT

fake="$tmp/fake_game"
cat > "$fake" <<'EOF'
#!/bin/bash
case "${1:-}" in
--scenario-list)
    echo "a/fast sandbox seed 1 timeout 30 s tags a/fast"
    echo "slow/b sandbox seed 1 timeout 30 s tags slow/b"
    echo "z/fast sandbox seed 1 timeout 30 s tags z/fast"
    ;;
--scenario)
    list="$2"
    if [ "$list" = "harness/exit-code" ] && [ "${RAYLIBGAME_SCENARIO_SELFTEST_FAIL:-}" = 1 ]; then exit 1; fi
    for name in $(echo "$list" | tr ',' ' '); do
        echo "scenario: === $name"
        case "$name" in
        slow/b) sleep 10; echo "scenario: $name -> PASS" ;;
        *) echo "scenario: $name -> PASS" ;;
        esac
    done
    ;;
esac
EOF
chmod +x "$fake"

fail=0
check() { # check <desc> <condition...>
    desc="$1"; shift
    if "$@"; then echo "ok: $desc"; else echo "FAIL: $desc"; fail=1; fi
}

start=$(date +%s)
out="$(NOGL_TIMEOUT=2 bash "$here/nogl_scenarios.sh" "$fake" 1 1 "$tmp/out" 2>&1)"
rc=$?
elapsed=$(( $(date +%s) - start ))
echo "$out"
check "timeout run exits 1" test "$rc" = 1
check "timeout run reports 1 of 3, still running slow/b" grep -Eq 'nogl: timeout after [0-9]+s: 1 of 3 scenarios with a verdict, still running: slow/b' <<< "$out"
check "timeout run finishes in under 8s (elapsed ${elapsed}s)" test "$elapsed" -lt 8

out="$(NOGL_TIMEOUT=30 bash "$here/nogl_scenarios.sh" "$fake" 1 1 "$tmp/out2" 2>&1)"
rc=$?
echo "$out"
check "normal run exits 0" test "$rc" = 0
check "normal run reports 3 passed" grep -q '3 passed' <<< "$out"

exit "$fail"
