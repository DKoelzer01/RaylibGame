#!/bin/bash
# A join before the dedicated server's fingerprint warm-up ends (#2824): the warm-up is held (test hook
# RAYLIBGAME_FINGERPRINT_HOLD) until the server has answered the early client 3 times, or that client gave up. It is answered "server is starting", retries and joins; the server answers
# it again and again during the warm-up (its main thread isn't held); its second attempt is left unanswered
# (RAYLIBGAME_TEST_STARTING_SILENT) and the client retries past that too; a wrong version is told so, not "starting".
# A sandbox world. Needs a GNS build: EXE (default build/gns/bin/game.exe). PORT (27998). Capped at 6 minutes.
# Prints "=== test_server_starting: PASS|FAIL" and exits 0 on PASS.
set -u
here="$(cd "$(dirname "$0")/.." && pwd)"
exe="${EXE:-$here/build/gns/bin/game.exe}"
port="${PORT:-27998}"
tmp="$(mktemp -d)"
win="$(cygpath -m "$tmp" 2>/dev/null || echo "$tmp")"
cat > "$tmp/server.cfg" <<EOF
# test_server_starting.sh (#2824)
save = $win/world/world.sav
port = $port
autosave_minutes = 0
seed = 42
idle_pause_seconds = 0
EOF
cd "$here"
log="$tmp/server.out"
( until [ -f "$tmp/stop" ]; do sleep 1; done; echo stop ) |
    RAYLIBGAME_FINGERPRINT_HOLD="$win/release" RAYLIBGAME_TEST_STARTING_SILENT=1 timeout 360 "$exe" --server "$win/server.cfg" --sandbox > "$log" 2>&1 &
sp=$!
trap 'touch "$tmp/stop"' EXIT
SECONDS=0
until grep -q "server: ready" "$log" 2>/dev/null || ! kill -0 "$sp" 2>/dev/null || [ $SECONDS -gt 150 ]; do sleep 1; done
grep -q "server: ready" "$log" || { echo "test_server_starting: the server never got ready ($(tail -1 "$log")) -> FAIL"; echo "=== test_server_starting: FAIL ($tmp)"; exit 1; }
# The loading screen's frames can outlast a client's 10 s under load: join once it has ended (the warm-up is still held).
until grep -q "World ready in\|the loading screen ended" "$log" 2>/dev/null || ! kill -0 "$sp" 2>/dev/null || [ $SECONDS -gt 200 ]; do sleep 1; done
RAYLIBGAME_TEST_PROTOCOL=1 timeout 60 "$exe" --join "127.0.0.1:$port" --name oldver --bench 3 > "$tmp/oldver.log" 2>&1
timeout 240 "$exe" --join "127.0.0.1:$port" --name early --bench 3 > "$tmp/early.log" 2>&1 &
cp=$!
until [ "$(grep -c "server is starting" "$log")" -ge 3 ] || grep -q "could not join" "$tmp/early.log" 2>/dev/null || ! kill -0 "$cp" 2>/dev/null; do sleep 1; done
touch "$tmp/release"; wait "$cp"
touch "$tmp/stop"; wait "$sp"
ok=1
need() { if grep -q "$1" "$2"; then echo "  ok: $3"; else echo "  MISSING: $3"; ok=0; fi; }
need "could not join .*different game version" "$tmp/oldver.log" "a wrong version is told so during the warm-up"
need "join: server is starting, trying again" "$tmp/early.log" "the early client is told the server is starting, and retries"
need "test: a Hello left unanswered" "$log" "one early attempt went unanswered (the client must retry past it)"
need "^join: joined" "$tmp/early.log" "the early client joins after the warm-up"
# The server's main thread answered while the warm-up ran: refusals before the line that ends it.
n=$(sed -n '/fingerprint.s samples took/q;p' "$log" | grep -c "refused connection [0-9]*: server is starting")
if [ "$n" -ge 3 ]; then echo "  ok: $n early joins answered during the warm-up"; else echo "  MISSING: 3 answers during the warm-up (got $n)"; ok=0; fi
grep -h "^join:" "$tmp/oldver.log" "$tmp/early.log" | head -8
grep -h "refused connection\|joined as session\|fingerprint\|TEMP" "$log" | head -12
echo "=== test_server_starting: $([ $ok -eq 1 ] && echo PASS || echo FAIL) ($tmp)"
[ $ok -eq 1 ]
