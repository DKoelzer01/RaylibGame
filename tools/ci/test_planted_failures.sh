#!/bin/bash
# (#3715) planted_failures.sh's own test: stub games stand in for the three scenarios.
# Run: bash tools/ci/test_planted_failures.sh
set -uo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
tmp="$(mktemp -d)"; trap 'rm -rf "$tmp"' EXIT
args='scen=""; prev=""; for a in "$@"; do [ "$prev" = "--scenario" ] && scen="$a"; prev="$a"; done'
{ echo '#!/bin/bash'; echo "$args"
  echo 'if [ -n "${RAYLIBGAME_PLANT:-}" ]; then echo "scenario: $scen -> FAIL (planted)"; exit 1'
  echo 'else echo "scenario: $scen -> PASS (3 checks, 0 failed; 1.0 s sim)"; exit 0; fi'; } > "$tmp/good"
{ echo '#!/bin/bash'; echo "$args"
  echo 'echo "scenario: $scen -> PASS (3 checks, 0 failed; 1.0 s sim)"'; } > "$tmp/always-pass"
printf '#!/bin/bash\nexit 0\n' > "$tmp/silent"
chmod +x "$tmp/good" "$tmp/always-pass" "$tmp/silent"
r1=ok; bash "$here/planted_failures.sh" "$tmp/good" "$tmp/o1" >/dev/null 2>&1 || r1=bad        # stubs behave: all 6 verdicts as expected -> exit 0
r2=ok; bash "$here/planted_failures.sh" "$tmp/always-pass" "$tmp/o2" >/dev/null 2>&1 && r2=bad # PASSes planted: the check must fail -> exit 1
r3=ok; bash "$here/planted_failures.sh" "$tmp/silent" "$tmp/o3" >/dev/null 2>&1 && r3=bad      # no verdict line: wrong
[ "$r1$r2$r3" = okokok ] || { echo "test_planted_failures: FAILED ($r1 $r2 $r3)"; exit 1; }
echo "test_planted_failures: ok"
