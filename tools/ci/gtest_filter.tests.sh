#!/bin/bash
# (#5092) Tests for tools/ci/gtest_filter.sh: an empty list gives "*" (and no report filter), listed tests become the
#   negative filter and the positive report filter, comments, blanks and CRLF are ignored.
#   bash tools/ci/gtest_filter.tests.sh      exit 0 = every case behaved
root=$(cd "$(dirname "$0")/../.." && pwd)
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
fail=0
# name, wanted output, list contents, [--only]
check() { local name=$1 want=$2 body=$3 mode=${4:-} got
    printf '%b' "$body" > "$tmp/list.txt"
    got=$(bash "$root/tools/ci/gtest_filter.sh" $mode "$tmp/list.txt")
    if [ "$got" = "$want" ]; then echo "ok   $name"; else echo "FAIL $name: got '$got', wanted '$want'"; fail=1; fi; }

check "empty list -> *" '*' ''
check "comments and blanks only -> *" '*' '# a\n\n   # b\n'
check "one test" '*-A.B' 'A.B | #1 | [Tools, until 2026-12-31] why\n'
check "two tests, comments between" '*-A.B:C.D' '# c\nA.B | #1 | [Tools, until 2026-12-31] x\n\n C.D|#2|[Tools, until 2026-12-31] y\n'
check "CRLF endings" '*-A.B:C.D' 'A.B | #1 | [Tools, until 2026-12-31] x\r\nC.D | #2 | [Tools, until 2026-12-31] y\r\n'
check "--only, empty list -> nothing" '' '# c\n' --only
check "--only, two tests" 'A.B:C.D' 'A.B | #1 | [Tools, until 2026-12-31] x\nC.D | #2 | [Tools, until 2026-12-31] y\n' --only
check "real list file parses" "$(bash "$root/tools/ci/gtest_filter.sh")" "$(cat "$root/tools/ci/known_gtest_failures.txt")\n"
exit $fail
