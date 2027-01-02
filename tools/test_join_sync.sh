#!/bin/bash
# Join-in-progress sync end to end (#776): a --host server whose world has many edits (--host-edits, 3000 dig strokes
# over 600 m around the start) and a --join client in a separate process, twice:
#   1. with nothing cached: it fetches every region, installs them, and its terrain fingerprint must equal the host's;
#   2. again under the same name: its cache (the client save's regions) matches, so it fetches only what changed since (at
#      most a tenth of the entries: the host's world moves on between the joins), and the
#      fingerprint still matches.
#   3. (#3699) with edits the server never saw, then /resync: the differing regions are dumped and fetched again.
#   4. (#3699) the same, without /resync: the automatic compare (every 10 s here, 10 minutes in play) does it.
# Needs a GNS build: EXE (default build/gns/bin/game.exe). PORT (default 27961). EDITS (default 3000). LAG_MS (30).
# Prints the "join: synced" lines, the host's fingerprints and "=== test_join_sync: PASS|FAIL". Capped at 15 minutes.
set -u
here="$(cd "$(dirname "$0")/.." && pwd)"
exe="${EXE:-$here/build/gns/bin/game.exe}"
port="${PORT:-27961}"
edits="${EDITS:-3000}"
lag="${LAG_MS:-30}"
name="syncer"
tmp="$(mktemp -d)"
cd "$here"
SECONDS=0
rm -rf "saves/mp_cache/client_$name.sav" "saves/mp_cache/client_$name.sav."* # (no cache to begin with)
RAYLIBGAME_SYNC_FINGERPRINT=1 "$exe" --host "$tmp/host.sav" --seed 42 --host-edits "$edits" --bench 900 --port "$port" > "$tmp/host.log" 2>&1 &
hp=$!
until grep -q "world ready" "$tmp/host.log" 2>/dev/null || ! kill -0 "$hp" 2>/dev/null || [ $SECONDS -gt 300 ]; do sleep 1; done
if ! grep -q "listening on port" "$tmp/host.log"; then echo "test_join_sync: the host never listened -> FAIL"; kill "$hp" 2>/dev/null; exit 1; fi
echo "test_join_sync: host up after ${SECONDS} s with $(grep -o '[0-9]* dig strokes' "$tmp/host.log") ($tmp)"
ok=1
for run in 1 2; do
    RAYLIBGAME_NET_LAG_MS="$lag" RAYLIBGAME_JOIN_OTHERS=0 timeout 400 "$exe" --join "127.0.0.1:$port" --name "$name" --bench 3 --test-join > "$tmp/client$run.log" 2>&1
    line="$(grep "^join: synced" "$tmp/client$run.log")"
    mine="$(echo "$line" | grep -o 'fingerprint [0-9a-f]*' | cut -d' ' -f2)"
    host="$(grep "terrain fingerprint" "$tmp/host.log" | tail -1 | grep -o '[0-9a-f]*$')"
    fetched="$(echo "$line" | grep -o 'synced: [0-9]* of [0-9]*' | cut -d' ' -f2)"
    echo "run $run: $(grep '^join: cache' "$tmp/client$run.log")"
    echo "run $run: $line"
    echo "run $run: host fingerprint $host"
    [ -n "$mine" ] && [ "$mine" = "$host" ] || { echo "run $run: fingerprints differ (or missing)"; ok=0; }
    # A rejoin fetches only what changed since: the host's world moves on between the joins (structures build near
    # players, animals), so a few entries may differ; with the cache it must be at most the changed regions plus the
    # plots (never cached), and never everything.
    total="$(echo "$line" | grep -o 'synced: [0-9]* of [0-9]*' | cut -d' ' -f4)"
    if [ "$run" -ge 2 ]; then
        change_line="$(grep "changed since previous snapshot" "$tmp/host.log" | tail -1)"
        changed="$(echo "$change_line" | sed -n 's/.*changed since previous snapshot: \([0-9]*\) regions.*/\1/p')"
        plots="$(echo "$change_line" | sed -n 's/.* \([0-9]*\) plots entries.*/\1/p')"
        echo "run $run: changed since previous snapshot: ${changed:-?} regions, ${plots:-?} plots entries (fetched $fetched of $total)"
        if [ -z "$change_line" ] || [ -z "${changed:-}" ] || [ -z "${plots:-}" ] || [ -z "${total:-}" ]; then echo "run $run: no usable 'changed since previous snapshot' line in host.log"; ok=0
        elif [ "${fetched:-999}" -gt $(( ${changed:-0} + ${plots:-0} )) ] || [ "${fetched:-0}" -ge "${total:-0}" ]; then echo "run $run: fetched $fetched of $total entries, want at most changed ($changed regions + $plots plots) and less than all"; ok=0; fi
    fi
done
# 3. (#3699) a client whose terrain drifted from the server's says /resync: only the differing regions come again, each
#    one written to saves/desync_dump.txt, and its fingerprint equals the host's afterwards.
rm -f saves/desync_dump.txt
RAYLIBGAME_JOIN_DESYNC=1 RAYLIBGAME_NET_LAG_MS="$lag" RAYLIBGAME_JOIN_OTHERS=0 timeout 400 "$exe" --join "127.0.0.1:$port" --name "$name" --bench 60 --test-join > "$tmp/client3.log" 2>&1
before="$(grep "^join: desynced" "$tmp/client3.log" | grep -o '[0-9a-f]*$')"
mine="$(grep "^join: after resync" "$tmp/client3.log" | grep -o '[0-9a-f]*$')"
host="$(grep "terrain fingerprint" "$tmp/host.log" | tail -1 | grep -o '[0-9a-f]*$')"
dumped="$(grep -c "^resync" saves/desync_dump.txt 2>/dev/null)"
grep -h "resync" "$tmp/client3.log"
echo "run 3: desynced $before, after resync $mine, host $host, ${dumped:-0} regions dumped"
[ -n "$mine" ] && [ "$mine" = "$host" ] && [ "$before" != "$host" ] || { echo "run 3: the resync did not bring the terrain back"; ok=0; }
# (20 strokes touch at most a few regions each: far fewer than the whole world)
[ "${dumped:-0}" -ge 1 ] && [ "${dumped:-0}" -le 160 ] || { echo "run 3: the desync dump has ${dumped:-0} lines"; ok=0; }
# 4. (#3699) the same drift, nobody asks: the automatic compare finds and fetches it.
rm -f saves/desync_dump.txt
RAYLIBGAME_JOIN_DESYNC=auto RAYLIBGAME_RESYNC_EVERY=10 RAYLIBGAME_NET_LAG_MS="$lag" RAYLIBGAME_JOIN_OTHERS=0 timeout 400 "$exe" --join "127.0.0.1:$port" --name "$name" --bench 60 --test-join > "$tmp/client4.log" 2>&1
before="$(grep "^join: desynced" "$tmp/client4.log" | grep -o '[0-9a-f]*$')"
mine="$(grep "^join: after resync" "$tmp/client4.log" | grep -o '[0-9a-f]*$')"
host="$(grep "terrain fingerprint" "$tmp/host.log" | tail -1 | grep -o '[0-9a-f]*$')"
dumped="$(grep -c "^resync" saves/desync_dump.txt 2>/dev/null)"
grep -h "resync" "$tmp/client4.log"
echo "run 4: desynced $before, after the automatic resync $mine, host $host, ${dumped:-0} regions dumped"
[ -n "$mine" ] && [ "$mine" = "$host" ] && [ "$before" != "$host" ] && [ "${dumped:-0}" -ge 1 ] || { echo "run 4: the automatic resync did not bring the terrain back"; ok=0; }
kill "$hp" 2>/dev/null; wait "$hp" 2>/dev/null
grep -h "join sync" "$tmp/host.log" | sed 's/^/host: /'
echo "=== test_join_sync: $([ $ok = 1 ] && echo PASS || echo FAIL) (${SECONDS} s; logs in $tmp)"
[ $ok = 1 ]
