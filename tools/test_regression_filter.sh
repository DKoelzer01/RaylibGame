#!/bin/bash
set -u
cd "$(dirname "$0")/.."
F='--test-save-split,--test-dam,--test-fall,--test-doorway,--test-quests,--test-netids,--test-inventory,--seed 9 --bench 3 --test-rivers'
out="$(bash tools/regression.sh planet --only headless --list --filter "$F")" || { echo "FAIL: filtered --list nonzero"; exit 1; }
[ "$(printf '%s\n' "$out" | grep -c .)" -eq 8 ] || { echo "FAIL: expected 8, got:"; printf '%s\n' "$out"; exit 1; }
for w in --test-save-split --test-dam --test-fall --test-doorway --test-quests --test-netids --test-inventory; do
    printf '%s\n' "$out" | grep -q -- "$w" || { echo "FAIL: missing $w"; exit 1; }
done
printf '%s\n' "$out" | grep -q -- '--seed 9 --bench 3 --test-rivers' || { echo "FAIL: missing seed-9 rivers"; exit 1; }
printf '%s\n' "$out" | grep -qE -- '--seed 42 --bench 3 --test-rivers|test-dam-(divert|break)' && { echo "FAIL: leaked test"; exit 1; }
bash tools/regression.sh planet --only headless --list --filter '--test-no-such-test' >/dev/null 2>err.txt && { echo "FAIL: unmatched exited 0"; exit 1; }
grep -q "matched no test" err.txt || { echo "FAIL: no unmatched message"; exit 1; }
bash tools/regression.sh planet --only headless --list --filter '--test-dam,--test-dammm' >/dev/null 2>err.txt && { echo "FAIL: mistyped exited 0"; exit 1; }
grep -q "token '--test-dammm' matched no test" err.txt || { echo "FAIL: bad token not named"; cat err.txt; exit 1; }
rm -f err.txt
out="$(bash tools/regression.sh planet --only headless --list --filter '--test-dam,--seed 42 --bench 3 --test-dam')" || { echo "FAIL: shared-test filter nonzero"; exit 1; }
[ "$(printf '%s\n' "$out" | grep -c .)" -eq 1 ] || { echo "FAIL: shared-test filter expected 1 line, got:"; printf '%s\n' "$out"; exit 1; }
echo "PASS: --filter ok"
