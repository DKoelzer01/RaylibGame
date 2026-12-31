#!/bin/bash
# (#4793) known_open_issues.sh: closed-issue lines fail, baseline-noted lines are exempt and unqueried.
#   bash tools/ci/known_open_issues.tests.sh        exit 0 = every case behaved
root=$(cd "$(dirname "$0")/../.." && pwd)
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
mkdir -p "$tmp/tools/ci" "$tmp/bin"
cp "$root/tools/ci/known_open_issues.sh" "$tmp/tools/ci/"
cat > "$tmp/bin/gh" <<'EOF'
#!/bin/bash
if [ "${1:-}" = auth ]; then exit 0; fi
printf '%s\n' "$*" >> "${GH_CALL_LOG:?}"
case "$*" in
    *issues/*)
        for a in "$@"; do case "$a" in *issues/*) n="${a##*issues/}" ;; esac; done
        # Real gh api returns .state lowercase; the stub must too, or the case fix is untested.
        case " ${FAKE_FAIL:-} " in *" $n "*) exit 1 ;; esac
        case " ${FAKE_CLOSED:-} " in *" $n "*) echo closed ;; *) echo open ;; esac ;;
esac
exit 0
EOF
chmod +x "$tmp/bin/gh"
export PATH="$tmp/bin:$PATH"
fail=0
check() { if [ "$2" = "$3" ]; then echo "ok   $1"; else echo "FAIL $1: got '$2', wanted '$3'"; fail=1; fi; }
run() { GH_CALL_LOG="$tmp/log" FAKE_CLOSED="${FAKE_CLOSED:-}" FAKE_FAIL="${FAKE_FAIL:-}" bash "$tmp/tools/ci/known_open_issues.sh" "$1" "${2:-0}" > "$tmp/out" 2>&1; echo $?; }
mkfix() { printf '%s\n' "$@" > "$tmp/fixture.txt"; }

# open-only: rc 0, both lines checked
mkfix '# comment' 'a -> FAIL | #42 | [Tools, until never] open' 'b -> FAIL | #43 | [Tools, until never] open'
FAKE_CLOSED="" rc=$(run "$tmp/fixture.txt"); check "open-only rc 0" "$rc" 0
check "open-only no ::error" "$(grep -c '::error' "$tmp/out" || true)" 0
# closed, file untouched: ::warning, rc 0 (one closed issue must not turn every PR red)
FAKE_CLOSED="43" rc=$(run "$tmp/fixture.txt"); check "closed untouched rc 0" "$rc" 0
check "closed untouched emits ::warning" "$(grep -c '::warning.*#43' "$tmp/out" || true)" 1
# closed, file touched: rc 1 with ::error
FAKE_CLOSED="43" rc=$(run "$tmp/fixture.txt" 1); check "closed touched rc 1" "$rc" 1
check "closed touched emits ::error" "$(grep -c '::error.*#43' "$tmp/out" || true)" 1
# baseline bracket tag: unqueried, rc 0 even though #1168 is fake-closed
mkfix 'fluid/u-bend-off -> FAIL | #1168 | [Water, until never, baseline] baseline by design: pits stand apart'
: > "$tmp/log"; FAKE_CLOSED="1168" rc=$(run "$tmp/fixture.txt"); check "baseline tag rc 0" "$rc" 0
check "baseline tag line unqueried" "$(grep -c 'issues/1168' "$tmp/log" || true)" 0
# duplicate #42 queried exactly once
mkfix 'a -> FAIL | #42 | [Tools, until never] open' 'b -> FAIL | #42 | [Tools, until never] open again'
: > "$tmp/log"; FAKE_CLOSED="" rc=$(run "$tmp/fixture.txt"); check "duplicate rc 0" "$rc" 0
check "duplicate #42 queried exactly once" "$(grep -c 'issues/42' "$tmp/log" || true)" 1
# KNOWN_OPEN_ISSUES=0: rc 0, empty log
mkfix 'a -> FAIL | #43 | [Tools, until never] open'
: > "$tmp/log"; FAKE_CLOSED="43" KNOWN_OPEN_ISSUES=0 GH_CALL_LOG="$tmp/log" bash "$tmp/tools/ci/known_open_issues.sh" "$tmp/fixture.txt" > "$tmp/out" 2>&1; check "KNOWN_OPEN_ISSUES=0 rc 0" "$?" 0
check "KNOWN_OPEN_ISSUES=0 empty log" "$(wc -l < "$tmp/log")" 0
# note prose mentioning baseline is NOT exempt: the words only in the note, no tag -> queried, warning
mkfix 'a -> FAIL | #44 | [Tools, until never] issue closed, not a baseline'
: > "$tmp/log"; FAKE_CLOSED="44" rc=$(run "$tmp/fixture.txt"); check "note-prose rc 0" "$rc" 0
check "note-prose emits ::warning" "$(grep -c '::warning.*#44' "$tmp/out" || true)" 1
check "note-prose line queried" "$(grep -c 'issues/44' "$tmp/log" || true)" 1
# "baseline by design" in the note alone does not exempt either
mkfix 'a -> FAIL | #45 | [Tools, until never] baseline by design'
FAKE_CLOSED="45" rc=$(run "$tmp/fixture.txt" 1); check "note-only touched rc 1" "$rc" 1
check "note-only emits ::error" "$(grep -c '::error.*#45' "$tmp/out" || true)" 1
# a bare word `baseline` in prose does not exempt (real #3461 line shape)
mkfix 'visual/skills-tab -> FAIL | #3461 | [UI/UX, until 2027-01-02] shot checks fail on baseline read/write; baseline dir to be inspected'
FAKE_CLOSED="3461" rc=$(run "$tmp/fixture.txt" 1); check "bare-baseline touched rc 1" "$rc" 1
check "bare-baseline emits ::error" "$(grep -c '::error.*#3461' "$tmp/out" || true)" 1
# gh api failure after auth is never an error: ::warning, counted unknown, rc 0
# (a lone failing query is also "all queries failed", so it takes the one-warning form)
mkfix 'a -> FAIL | #999 | [Tools, until never] open'
FAKE_FAIL="999" rc=$(run "$tmp/fixture.txt" 1); check "gh-fail rc 0" "$rc" 0
check "gh-fail one ::warning" "$(grep -c '^::warning' "$tmp/out" || true)" 1
check "gh-fail counts unknown" "$(grep -c '1 unknown' "$tmp/out" || true)" 1
# a single failure among good queries stays a per-line ::warning
mkfix 'a -> FAIL | #42 | [Tools, until never] open' 'b -> FAIL | #999 | [Tools, until never] open'
FAKE_FAIL="999" rc=$(run "$tmp/fixture.txt" 1); check "mixed-fail rc 0" "$rc" 0
check "mixed-fail per-line ::warning" "$(grep -c '::warning.*#999' "$tmp/out" || true)" 1
# every query fails: ONE ::warning for the run, not one per line
mkfix 'a -> FAIL | #998 | [Tools, until never] open' 'b -> FAIL | #999 | [Tools, until never] open'
FAKE_FAIL="998 999" rc=$(run "$tmp/fixture.txt" 1); check "all-fail rc 0" "$rc" 0
check "all-fail one ::warning" "$(grep -c '^::warning' "$tmp/out" || true)" 1
check "all-fail warning text" "$(grep -c 'no issue state readable, 2 line(s) not checked' "$tmp/out" || true)" 1
exit $fail
