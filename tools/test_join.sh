#!/bin/bash
# --join end to end (#341 core, #339): a --host server and two --join clients, three separate processes on loopback.
# Each client regenerates the server's world from the Welcome (fingerprint must match), starts at the server's state, walks
# 8 s predicting itself, follows the server's world clock, and sees the other client walking (--test-join in main.cpp).
# Needs a GNS build: EXE (default build/gns/bin/game.exe). PORT (default 27951). LAG_MS: simulated lag on the clients (30).
# Prints the clients' "bench: join" lines and "=== test_join: N PASS, M FAIL". Whole run capped at 15 minutes.
set -u
here="$(cd "$(dirname "$0")/.." && pwd)"
. "$here/tools/join_verdict.sh" # (#6141) carol_verdict / print_join_timeline
exe="${EXE:-$here/build/gns/bin/game.exe}"
port="${PORT:-27951}"
lag="${LAG_MS:-30}"
tmp="$(mktemp -d)"
cd "$here"
SECONDS=0
# A non-default world (#757): WORLDGEN="ocean 0.4 mountains 1.6 erosion 0" (key value pairs) becomes the host save's sidecar
# before it generates; SANDBOX=1 hosts the flat test plane. The clients get both in the Welcome (the fingerprint must match).
if [ -n "${WORLDGEN:-}" ]; then
    printf '%s %s\n' ${WORLDGEN} > "$tmp/host.sav.worldgen"
    echo "test_join: host world-gen settings: $(tr '\n' ' ' < "$tmp/host.sav.worldgen")"
fi
sandbox=""; [ "${SANDBOX:-0}" = "1" ] && sandbox="--sandbox"
# (#1223/#1224) A creature on the brain: the host spawns a thornback by the first player, it bites, the host wears it down;
# both clients must see its health fall and its death (CREATURE=0: off).
# (#2294) The host's world from a warm erosion bake: seed 42's from the benches (the runner keeps one in its run folder:
# EROSION_CACHE). The cache is keyed on the bake's parameters, so a WORLDGEN or SANDBOX world that doesn't match bakes
# again; without one, the host bakes cold (minutes on the runner) and the wait below can run out.
cache="${EROSION_CACHE:-saves/bench.sav.erosion}"
if [ -f "$cache" ]; then cp "$cache" "$tmp/host.sav.erosion"; echo "test_join: the host starts from the erosion bake $cache"
else echo "test_join: no erosion bake at $cache: the host bakes from cold"; fi
export RAYLIBGAME_JOIN_CREATURE="${CREATURE:-1}"
"$exe" --host "$tmp/host.sav" --seed 42 $sandbox --bench 600 --port "$port" > "$tmp/host.log" 2>&1 &
hp=$!
until grep -q "listening on port" "$tmp/host.log" 2>/dev/null || ! kill -0 "$hp" 2>/dev/null || [ $SECONDS -gt 300 ]; do sleep 1; done
if ! grep -q "listening on port" "$tmp/host.log"; then
    echo "test_join: the host never listened ($(tail -1 "$tmp/host.log")) -> FAIL"; kill "$hp" 2>/dev/null; exit 1
fi
until grep -q "world ready" "$tmp/host.log" 2>/dev/null || [ $SECONDS -gt 300 ]; do sleep 1; done
echo "test_join: host up after ${SECONDS} s ($tmp)"
# The clients regenerate the same world. (#998) They have no erosion bake: each downloads the host's (two cold bakes side
# by side outran the clients' 600 s on the deweyserver runner, #1028; before #998 the script copied the host's file in).
# (#2261) The clients keep one bake per world (saves/mp_cache/world_<seed>_<key>.erosion): the world's file and any
# per-name ones are removed first, so carol (below) can load only what alice and bob downloaded.
mkdir -p saves/mp_cache
rm -f saves/mp_cache/world_42_*.erosion saves/mp_cache/client_alice.sav.erosion saves/mp_cache/client_bob.sav.erosion saves/mp_cache/client_carol.sav*
cpids=()
for n in alice bob; do
    shot=""; [ "$n" = bob ] && shot="bench_join_bob.png" # bob turns to alice and takes a picture (in the working directory)
    # (#828) TEAM=1 (default): alice invites bob into her team and leaves early (they walk together in the first 8 s), so bob
    # sees her "last seen" in his usual 20 s (staying longer left him to the creature: a death's respawn failed his prediction)
    linger=20; [ "${TEAM:-1}" = 1 ] && [ "$n" = alice ] && linger=5
    RAYLIBGAME_JOIN_SHOT="$shot" RAYLIBGAME_NET_LAG_MS="$lag" RAYLIBGAME_JOIN_OTHERS=1 RAYLIBGAME_JOIN_LINGER=$linger RAYLIBGAME_JOIN_TEAM="${TEAM:-1}" \
        timeout 600 "$exe" --join "127.0.0.1:$port" --name "$n" --bench 3 --test-join > "$tmp/$n.log" 2>&1 &
    cpids+=($!)
done
for c in "${cpids[@]}"; do wait "$c"; done
# (#2261) A later join under a new name loads the world's bake (the playtest's rejoin baked 284 s): carol has no
# client_carol.sav.erosion, so "loaded" can only be the world_* file alice and bob share.
fail_cache=""; fail_clock=""
# (#797) carol's clock also snaps 3 s as she takes the server's state (a late pong): no big correction may follow.
RAYLIBGAME_JOIN_CLOCK_JUMP=3 RAYLIBGAME_NET_LAG_MS="$lag" RAYLIBGAME_JOIN_OTHERS=0 RAYLIBGAME_JOIN_LINGER=0 RAYLIBGAME_JOIN_TEAM=0 RAYLIBGAME_JOIN_CREATURE=0 \
        timeout 300 "$exe" --join "127.0.0.1:$port" --name carol --bench 3 --test-join > "$tmp/carol.log" 2>&1
carol_rc=$?
if [ -f "$tmp/host.sav.erosion" ]; then
    # The client's own verdict line ("join: erosion bake (carol): loaded the cache"; the [Erosion] lines go to log.txt).
    caches=$(grep -h "^join: erosion cache" "$tmp/alice.log" "$tmp/bob.log" "$tmp/carol.log" | sort -u | wc -l)
    bake=$(grep -ho "^join: erosion bake (carol): .*" "$tmp/carol.log" | head -1)
    ready=$(grep -ho "World ready in [0-9.]* s" "$tmp/carol.log" | head -1)
    if [ "$bake" != "join: erosion bake (carol): loaded the cache" ] || [ "$caches" != 1 ]; then
        echo "test_join: rejoin cache (#2261): carol '${bake:-no verdict}', $ready, $caches distinct cache paths -> FAIL"; print_join_timeline carol "$tmp/carol.log"; fail_cache=1
    else
        echo "test_join: rejoin cache (#2261): carol loaded $(grep -ho 'saves/mp_cache/world_[^ ]*' "$tmp/carol.log" | head -1), $ready -> PASS"
    fi
fi
# (#6141) The verdict names why carol failed (not reached / big correction / hook missing) and
# prints her log's time line; the PASS line and its condition are unchanged.
if [ -f "$tmp/carol.log" ]; then
    # (#2720) A carol the host never answered got no world clock: the test hook never ran, so this says nothing of the snap.
    if grep -q "^join: could not join .*: no answer from " "$tmp/carol.log"; then
        echo "test_join: carol could not join (#2720) -> FAIL"; grep -h "^join: could not join\|^bench: join" "$tmp/carol.log"; print_join_timeline carol "$tmp/carol.log"; fail_clock=1
    elif ! carol_verdict "$tmp/carol.log" "$carol_rc" 300; then
        fail_clock=1
    fi
fi
# (#998) alice and bob each downloaded the host's bake and baked nothing themselves.
fail_ship=""
if [ -f "$tmp/host.sav.erosion" ]; then
    for n in alice bob; do
        if grep -q "baked the planet" "$tmp/$n.log" || ! grep -q "^join: erosion bake from the server: done" "$tmp/$n.log"; then
            echo "test_join: bake download (#998): $n $(grep -ho '^join: erosion bake from the server: .*\|baked the planet.*in [0-9.]* s' "$tmp/$n.log" | tail -1) -> FAIL"; print_join_timeline "$n" "$tmp/$n.log"; fail_ship=1
        else
            echo "test_join: bake download (#998): $n $(grep -ho '^join: erosion bake from the server: done.*' "$tmp/$n.log") -> PASS"
        fi
    done
fi
# (#2523) The river network: the host's and every client's own (built, or loaded from its stored file) hold the same content.
fail_rivers=""
host_riv=$(grep -ho "^rivers: network .*content [0-9a-f]*" "$tmp/host.log" | head -1 | grep -o "[0-9a-f]*$")
for n in alice bob carol; do
    [ -f "$tmp/$n.log" ] || continue
    c_riv=$(grep -ho "^rivers: network .*content [0-9a-f]*" "$tmp/$n.log" | head -1)
    if [ -z "$host_riv" ] || [ -z "$c_riv" ]; then echo "test_join: river network (#2523): $n '${c_riv:-none}', host '${host_riv:-none}' (not reported: not checked)"
    elif [ "${c_riv##* }" != "$host_riv" ]; then echo "test_join: river network (#2523): $n '$c_riv' vs host $host_riv -> FAIL"; print_join_timeline "$n" "$tmp/$n.log"; fail_rivers=1
    else echo "test_join: river network (#2523): $n '$c_riv' = host -> PASS"; fi
done
sleep 1
kill "$hp" 2>/dev/null; wait "$hp" 2>/dev/null
grep -h "^join:\|^bench: join" "$tmp/alice.log" "$tmp/bob.log"
grep -h "joined as session\|left" "$tmp/host.log" | sed 's/^/host: /'
grep -h "^host: creature" "$tmp/host.log"
grep -h "^join: creature" "$tmp/alice.log" "$tmp/bob.log"
if [ "${CREATURE:-1}" = "1" ] && ! grep -q "^host: creature: fell (bites on players [1-9]" "$tmp/host.log"; then echo "test_join: the creature bit nobody (the host counts its bites) -> FAIL"; fail_bite=1; fi
pass=$(cat "$tmp/alice.log" "$tmp/bob.log" | grep "^bench: join" | grep -c "PASS"); fail=$((2 - pass))
# (#6141) A client with no bench: join PASS (timed out, or the bench itself FAIL) gets its time line too.
for n in alice bob; do
    if [ -f "$tmp/$n.log" ] && ! grep -q "^bench: join.*PASS" "$tmp/$n.log"; then print_join_timeline "$n" "$tmp/$n.log"; fi
done
echo "=== test_join: $pass PASS, $fail FAIL (logs in $tmp)"
[ "$fail" -eq 0 ] && [ -z "${fail_bite:-}" ] && [ -z "$fail_cache" ] && [ -z "$fail_ship" ] && [ -z "$fail_rivers" ] && [ -z "$fail_clock" ]
