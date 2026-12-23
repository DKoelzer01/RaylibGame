#!/bin/bash
# Tests end_step_processes.sh on processes this test starts itself.
here=$(cd "$(dirname "$0")" && pwd)
fails=0
chk() { if [ "$2" = "$3" ]; then echo "  ok   $1"; else echo "  FAIL $1: got '$2', want '$3'"; fails=$((fails + 1)); fi; }
alive() { if kill -0 "$1" 2> /dev/null && ! grep -q '^State:.Z' "/proc/$1/status" 2> /dev/null; then echo yes; else echo no; fi; }

tmp=$(mktemp -d)
mark="test-$$-a"
# a marked tree: a shell with a child in its own session (a process group kill would miss it)
RAYLIBGAME_STEP_MARK="$mark" bash -c 'setsid sleep 60 & echo $! > "$1"; wait' _ "$tmp/child" > /dev/null 2>&1 &
parent=$!
RAYLIBGAME_STEP_MARK="$mark-other" sleep 60 > /dev/null 2>&1 &
other=$!
for _ in $(seq 50); do [ -s "$tmp/child" ] && break; sleep 0.1; done
child=$(cat "$tmp/child")
sleep 0.2

bash "$here/end_step_processes.sh" "$mark" > "$tmp/out"
chk "exit code" "$?" 0
# no wait on the shell here: it would return once the sleep ended by itself. Poll for at most 3 s, well under the 60 s.
for _ in $(seq 30); do [ "$(alive "$parent")$(alive "$child")" = nono ] && break; sleep 0.1; done
chk "the marked shell ended" "$(alive "$parent")" no
chk "its child in another session ended" "$(alive "$child")" no
chk "a process with a longer mark stays" "$(alive "$other")" yes
chk "it warns" "$(grep -c '::warning::' "$tmp/out")" 1
out=$(bash "$here/end_step_processes.sh" "$mark"); chk "nothing left: silent, exit 0" "$?:$out" "0:"

kill "$other" 2> /dev/null
rm -rf "$tmp"
[ "$fails" -eq 0 ] && echo "end_step_processes tests: PASS" || echo "end_step_processes tests: FAIL ($fails)"
exit "$fails"
