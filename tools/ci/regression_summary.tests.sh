#!/bin/bash
# regression_summary.sh: a test with no PASS/FAIL/SKIP line is a new failure named "no verdict" (#6705), even if the known file lists it.
#   bash tools/ci/regression_summary.tests.sh        exit 0 = every case behaved
root=$(cd "$(dirname "$0")/../.." && pwd)
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
fail=0
run() { # $1 log $2 known file -> sets rc and out
  out=$(bash "$root/tools/ci/regression_summary.sh" "$1" "$2" 2>&1); rc=$?
}
check() { # name wanted-rc needle (must appear in out) [absent needle]
  if [ "$rc" -ne "$2" ]; then echo "FAIL $1: exit $rc, wanted $2"; echo "$out" | sed 's/^/     /'; fail=1; return; fi
  case "$out" in *"$3"*) ;; *) echo "FAIL $1: missing '$3'"; echo "$out" | sed 's/^/     /'; fail=1; return;; esac
  if [ -n "${4:-}" ]; then case "$out" in *"$4"*) echo "FAIL $1: unexpected '$4'"; fail=1; return;; esac; fi
  echo "ok   $1"
}
mklog() { printf '%s\n' "$@" > "$tmp/$1.log"; }
: > "$tmp/none.txt"
printf -- '--test-known --seed 42 --bench 3 | #999\n' > "$tmp/known.txt"

mklog nov '=== --test-nothing --seed 42 --bench 3' 'bench: still loading' '--- 7 s' '=== regression (planet)'
run "$tmp/nov.log" "$tmp/none.txt"; check "no verdict -> exit 1, named no verdict" 1 '**no verdict (new)**' '| - |'
case "$out" in *'1 new failures'*) ;; *) echo "FAIL no verdict: totals do not count it"; fail=1;; esac

mklog novknown '=== --test-known --seed 42 --bench 3' 'bench: still loading' '--- 7 s' '=== regression (planet)'
run "$tmp/novknown.log" "$tmp/known.txt"; check "no verdict listed in known -> still new" 1 '**no verdict (new)**'

mklog ok '=== --test-pass --seed 42 --bench 3' 'bench: ok: PASS' '--- 5 s' '=== --test-skip --seed 42 --bench 3' 'bench: skipped: SKIP' '--- 1 s' '=== regression (planet)'
run "$tmp/ok.log" "$tmp/none.txt"; check "pass and skip -> green" 0 '| PASS | 5 | --test-pass --seed 42 --bench 3 |'

mklog knownfail '=== --test-known --seed 42 --bench 3' 'bench: bad: FAIL' '--- 5 s' '=== regression (planet)'
run "$tmp/knownfail.log" "$tmp/known.txt"; check "known fail -> green, named known" 0 'FAIL (known #999)'

mklog newfail '=== --test-bad --seed 42 --bench 3' 'bench: bad: FAIL' '--- 5 s' '=== regression (planet)'
run "$tmp/newfail.log" "$tmp/none.txt"; check "new fail -> exit 1" 1 '**FAIL (new)**'
exit $fail
