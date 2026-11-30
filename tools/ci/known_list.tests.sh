#!/bin/bash
# (#2469) known_list.sh with one list file: a "(nogl only)" line belongs to the null-GL shards' view and to nobody else's.
#   bash tools/ci/known_list.tests.sh        exit 0 = every case behaved
root=$(cd "$(dirname "$0")/../.." && pwd)
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
mkdir -p "$tmp/tools/ci"
cp "$root/tools/ci/known_list.sh" "$tmp/tools/ci/"
printf '#!/bin/bash\n' > "$tmp/tools/ci/quarantine_list.sh"          # no quarantine lines in this fixture
cat > "$tmp/tools/ci/known_failures.txt" <<'EOF'
# header comment
runner flake -> FAIL | #1 | [Tools, until 2026-12-05] runner and GPU only
water/x -> FAIL | #2 | [Water, until 2026-12-05] fast null-GL sim (nogl only)
EOF
fail=0
view() { KNOWN_FAILURES_LOCAL_ONLY=1 bash "$tmp/tools/ci/known_list.sh" "$@"; }
check() { if [ "$2" = "$3" ]; then echo "ok   $1"; else echo "FAIL $1: got '$2', wanted '$3'"; fail=1; fi; }
check "default view has the runner line" "$(view | grep -c 'runner flake')" 1
check "default view drops the (nogl only) line" "$(view | grep -c 'water/x')" 0
check "nogl view has the (nogl only) line" "$(view known_failures_nogl.txt | grep -c 'water/x')" 1
check "nogl view drops the runner line" "$(view known_failures_nogl.txt | grep -c 'runner flake')" 0
exit $fail
