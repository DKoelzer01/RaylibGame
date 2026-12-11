#!/bin/bash
# (#2468) mark_failures.sh --verdict: a missing scenario log must not read as "1 NEW" when the part's results all passed
# (run 46266622488: 85 of 85 passed, the log was gone, the verdict said red); a missing log with no results still breaks it.
#   bash tools/ci/mark_failures.tests.sh        exit 0 = every case behaved
root=$(cd "$(dirname "$0")/../.." && pwd)
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
fail=0
# (#3072) A fixture known-failures list, so the "known" case doesn't depend on the live list's lines (the sweep in #3073
# removed the #1421 join line and turned this test red on every PR): the scripts run from a copy beside the fixture.
fx="$tmp/fixture"; mkdir -p "$fx/tools/ci"
cp "$root/tools/ci/mark_failures.sh" "$root/tools/ci/known_list.sh" "$root/tools/ci/quarantine_list.sh" "$fx/tools/ci/"
echo 'bench: join \([a-z]+, session          | #1421 | [fixture] the join test case below' > "$fx/tools/ci/known_failures.txt"
: > "$fx/tools/ci/nightly_scenarios.txt"
verdict() { KNOWN_FAILURES_LOCAL_ONLY=1 GITHUB_STEP_SUMMARY="$tmp/summary.md" bash "$fx/tools/ci/mark_failures.sh" --verdict "$1" "$@" > "$tmp/out.txt" 2>&1; }
expect() { # name, wanted exit code, run dir
  verdict "$3"; local rc=$?
  if [ $rc -eq $2 ]; then echo "ok   $1"; else echo "FAIL $1: exit $rc, wanted $2"; sed 's/^/     /' "$tmp/out.txt"; fail=1; fi
}
mk() { rm -rf "$tmp/$1"; mkdir -p "$tmp/$1/scenarios/part1/a"; }

mk gone-passed; echo "scenarios-1.log 1" > "$tmp/gone-passed/rc-part1.txt"
echo '{"scenario": "a", "verdict": "PASS"}' > "$tmp/gone-passed/scenarios/part1/a/results.json"
expect "log missing, every results.json passed -> green" 0 "$tmp/gone-passed"

mk gone-failed; echo "scenarios-1.log 1" > "$tmp/gone-failed/rc-part1.txt"
echo '{"scenario": "a", "verdict": "FAIL"}' > "$tmp/gone-failed/scenarios/part1/a/results.json"
expect "log missing, a results.json failed -> red" 1 "$tmp/gone-failed"

mk gone-empty; echo "scenarios-1.log 1" > "$tmp/gone-empty/rc-part1.txt"; rm -rf "$tmp/gone-empty/scenarios"
expect "log missing, no results at all -> red" 1 "$tmp/gone-empty"

mk other-part; echo "scenarios-1.log 1" > "$tmp/other-part/rc-part1.txt"; mkdir -p "$tmp/other-part/scenarios/part2/b"
echo '{"scenario": "b", "verdict": "PASS"}' > "$tmp/other-part/scenarios/part2/b/results.json"; rmdir "$tmp/other-part/scenarios/part1/a" "$tmp/other-part/scenarios/part1"
expect "log missing, only another part passed -> red" 1 "$tmp/other-part"

mk not-pass; echo "scenarios-1.log 1" > "$tmp/not-pass/rc-part1.txt"
echo '{"scenario": "a", "verdict": "SKIP"}' > "$tmp/not-pass/scenarios/part1/a/results.json"
expect "log missing, a verdict that is not PASS -> red" 1 "$tmp/not-pass"

mk clean; echo "scenarios-1.log 0" > "$tmp/clean/rc-part1.txt"; echo "scenario: a -> PASS (1 checks)" > "$tmp/clean/scenarios-1.log"
expect "clean part -> green" 0 "$tmp/clean"

mk newfail; echo "scenarios-1.log 1" > "$tmp/newfail/rc-part1.txt"
printf 'scenario: zz/never-heard-of-it -> FAIL: x\nscenario: === zz/never-heard-of-it FAIL in 1 s\n' > "$tmp/newfail/scenarios-1.log"
expect "an unknown failing scenario -> red" 1 "$tmp/newfail"

# the server and join tests (rc-join.txt, join-logs/join.log)
mkj() { rm -rf "$tmp/$1"; mkdir -p "$tmp/$1/join-logs"; echo "join-logs/join.log $2" > "$tmp/$1/rc-join.txt"; }
mkj join-known 1; echo 'bench: join (alice, session 2): world fingerprint matches 1; saw 0 other player(s) (want 1) -> FAIL' > "$tmp/join-known/join-logs/join.log"
expect "join step red on known #1421 lines only -> green" 0 "$tmp/join-known"
mkj join-new 1; printf 'bench: join (alice, session 2): saw 0 other player(s) (want 1) -> FAIL\njoin: something else entirely -> FAIL\n' > "$tmp/join-new/join-logs/join.log"
expect "join step with an unknown FAIL line -> red" 1 "$tmp/join-new"
mkj join-broke 1; echo "test_join: host did not start" > "$tmp/join-broke/join-logs/join.log"
expect "join step exited non-zero with no FAIL line -> red" 1 "$tmp/join-broke"
mkj join-killed started; echo "join: creature (alice): saw 0, health -1 -> -1 before it fell, fell 0, hits taken 0.0 -> FAIL" > "$tmp/join-killed/join-logs/join.log"
expect "join step killed by its timeout -> red" 1 "$tmp/join-killed"
mkj join-clean 0; echo "join: ok -> PASS" > "$tmp/join-clean/join-logs/join.log"
expect "join step clean -> green" 0 "$tmp/join-clean"

# (#2468) the planned count (third field of rc-partN.txt): a part that ran 3 of 40, all PASS, then lost its log
mk short; echo "scenarios-1.log 1 40" > "$tmp/short/rc-part1.txt"
for i in 1 2 3; do mkdir -p "$tmp/short/scenarios/part1/s$i"; echo '{"scenario": "s", "verdict": "PASS"}' > "$tmp/short/scenarios/part1/s$i/results.json"; done
expect "log missing, 3 of 40 planned all PASS -> red" 1 "$tmp/short"
mk full; echo "scenarios-1.log 1 1" > "$tmp/full/rc-part1.txt"
echo '{"scenario": "a", "verdict": "PASS"}' > "$tmp/full/scenarios/part1/a/results.json"
expect "log missing, every planned scenario passed -> green" 0 "$tmp/full"
exit $fail
