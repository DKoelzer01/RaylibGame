#!/bin/bash
# (#3519) taa_log_extract.sh: the metric and held-by-world-work lines are kept with their line numbers, the rest is dropped.
#   bash tools/ci/taa_log_extract.tests.sh        exit 0 = every case behaved
root=$(cd "$(dirname "$0")/../.." && pwd)
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
# Fixture log: the two convergence metrics, the heartbeat line, and one unrelated line.
cat > "$tmp/log.txt" <<'EOF'
scenario: metric converged: worst frame-to-frame mean difference = 0.42 /255
scenario: metric converged: worst share of channel values differing by more than 8 = 0.031
scenario: render/taa-resolve heartbeat: step 3/10 'resolve' t=12.0 s (sim 9.5 s, 2.5 s of it held by world work, wall 30 s)
budget: wall 16.0 ms, busy 8.0 ms
EOF
: > "$tmp/empty.txt"
fail=0
out=$(bash "$root/tools/ci/taa_log_extract.sh" "$tmp/log.txt")
check() { if echo "$2" | grep -q "$3"; then echo "ok   $1"; else echo "FAIL $1: '$3' missing from '$2'"; fail=1; fi; }
check "extracts both metric lines with line numbers" "$out" "1: scenario: metric converged: worst frame-to-frame mean difference"
check "extracts both metric lines with line numbers" "$out" "2: scenario: metric converged: worst share"
check "extracts the held-by-world-work line" "$out" "3: scenario: render/taa-resolve heartbeat"
check "extracts the held-by-world-work line" "$out" "of it held by world work"
if echo "$out" | grep -q "budget:"; then echo "FAIL skips unrelated lines: 'budget:' kept in '$out'"; fail=1; else echo "ok   skips unrelated lines"; fi
: > "$tmp/empty.txt"
empty=$(bash "$root/tools/ci/taa_log_extract.sh" "$tmp/empty.txt"); rc=$?
if [ -n "$empty" ]; then echo "FAIL no match prints nothing: output '$empty'"; fail=1; else echo "ok   no match prints nothing"; fi
if [ "$rc" -ne 0 ]; then echo "FAIL no match prints nothing: exit $rc, wanted 0"; fail=1; else echo "ok   no match prints nothing"; fi
bash "$root/tools/ci/taa_log_extract.sh"; rc=$?
if [ "$rc" -ne 2 ]; then echo "FAIL no argument exits 2: exit $rc, wanted 2"; fail=1; else echo "ok   no argument exits 2"; fi
bash "$root/tools/ci/taa_log_extract.sh" "$tmp/missing.txt"; rc=$?
if [ "$rc" -ne 2 ]; then echo "FAIL missing file exits 2: exit $rc, wanted 2"; fail=1; else echo "ok   missing file exits 2"; fi
exit $fail
