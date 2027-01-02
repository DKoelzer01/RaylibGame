#!/bin/bash
# (#6141) join_verdict.sh: carol_verdict names why a FAIL happened and prints the time line;
# the PASS/FAIL verdict must equal the old inline condition in test_join.sh on every case.
#   bash tools/join_verdict.tests.sh        exit 0 = every case behaved
root=$(cd "$(dirname "$0")/.." && pwd)
. "$root/tools/join_verdict.sh"
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
fail=0
old_verdict() { # the pre-#6141 inline condition: hook + bench + no big correction
    if grep -q '^join: test hook: world clock moved' "$1" && grep -q '^bench: join' "$1" && ! grep -q '^join: big correction' "$1"; then echo PASS; else echo FAIL; fi
}
check() { if [ "$2" = "$3" ]; then echo "ok   $1"; else echo "FAIL $1: got '$2', wanted '$3'"; fail=1; fi; }
run() { # name log rc limit
    out=$(carol_verdict "$2" "$3" "$4" 2>&1); rc=$?
    verdict=$(grep -m1 'clock snap at join' <<< "$out" | grep -oE -- '-> (PASS|FAIL)')
    check "$1 verdict matches old script" "$verdict" "-> $(old_verdict "$2")"
    check "$1 exit code" "$rc" "$([ "$verdict" = '-> PASS' ] && echo 0 || echo 1)"
    printf '%s\n' "$out" > "$tmp/$1.out"
}

# pass: hook, bench, no big correction
printf 'join: joined 127.0.0.1:27951 as carol\njoin: synced: 1 of 1 entries fetched\njoin: test hook: world clock moved 3 s\njoin: erosion bake (carol): loaded the cache\nbench: join (carol, session 3): PASS\n' > "$tmp/pass.log"
run pass "$tmp/pass.log" 0 300
check "pass prints no reason" "$(grep -c 'reason:' "$tmp/pass.out")" 0

# not reached with timeout: no bench line, hook present, exit 124
printf 'join: joined 127.0.0.1:27951 as carol\njoin: test hook: world clock moved 3 s\njoin: synced: 1 of 1 entries fetched\n' > "$tmp/timeout.log"
run timeout "$tmp/timeout.log" 124 300
check "timeout names not reached + killed by limit" "$(grep -c 'not reached: no bench: join line (hook line present, carol exit 124; killed by the 300 s limit)' "$tmp/timeout.out")" 1
check "timeout prints time line" "$(grep -c 'time line (carol)' "$tmp/timeout.out")" 1

# big correction: real clock fault, line printed
printf 'join: joined 127.0.0.1:27951 as carol\njoin: test hook: world clock moved 3 s\njoin: big correction (#797): 12.345 m at ackInput 9\nbench: join (carol, session 3): FAIL\n' > "$tmp/big.log"
run big "$tmp/big.log" 1 300
check "big correction named with its line" "$(grep -c 'reason: big correction: join: big correction (#797): 12.345 m' "$tmp/big.out")" 1

# hook missing although bench: join is there
printf 'join: joined 127.0.0.1:27951 as carol\njoin: synced: 1 of 1 entries fetched\nbench: join (carol, session 3): PASS\n' > "$tmp/nohook.log"
run nohook "$tmp/nohook.log" 0 300
check "hook missing named" "$(grep -c 'reason: hook line missing although bench: join is there' "$tmp/nohook.out")" 1

# not reached, self-exit: hook missing, exit 1, no limit wording
printf 'join: could not join 127.0.0.1:27951: no answer from the host\n' > "$tmp/selfexit.log"
run selfexit "$tmp/selfexit.log" 1 300
check "self-exit names hook missing" "$(grep -c 'not reached: no bench: join line (hook line missing, carol exit 1)' "$tmp/selfexit.out")" 1

# (#2720) test_join.sh runs without drawing, asks for no screenshot, and names a failed download.
check "test_join exports NO_RENDER" "$(grep -c '^export RAYLIBGAME_NO_RENDER=1' "$root/tools/test_join.sh")" 1
check "test_join asks for no screenshot" "$(grep -c 'JOIN_SHOT\|bench_join_bob' "$root/tools/test_join.sh" || true)" 0
check "carol branch matches bench could-not-join" "$(grep -c 'bench: join: could not join' "$root/tools/test_join.sh")" 1
check "carol branch still matches no answer" "$(grep -c 'no answer from' "$root/tools/test_join.sh")" 1

exit $fail
