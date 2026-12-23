#!/bin/bash
# PROBE (#5439, scratch branch only): host a one-plot factory of N machines, join it with a client, 3 samples.
n="$1"
tmp="$(mktemp -d)"
now() { date +%s.%N; }
echo "PROBE N=$n load $(cut -d' ' -f1-3 /proc/loadavg)"
PROBE_N=$n PROBE_PER_PLOT=$n PROBE_SAVEPATH="$tmp/gen.sav" timeout 300 "$GAME" --scenario probe/layout --scenario-no-record > "$tmp/gen.log" 2>&1
grep -a "^PROBE CASE" "$tmp/gen.log"; echo "--- first appearance (gaps in the generating run)"; grep -a "^PROBE gap" "$tmp/gen.log" | cut -c1-600
ls "$tmp"
[ -f "$tmp/gen.sav" ] || { tail -30 "$tmp/gen.log"; exit 1; }
for s in $(seq ${PROBE_SAMPLES:-3}); do
    d="$tmp/s$s"; mkdir -p "$d"
    for f in "$tmp"/gen.sav*; do cp "$f" "$d/host.sav${f#"$tmp/gen.sav"}"; done
    port=$((28100 + s))
    "$GAME" --host "$d/host.sav" --seed 42 --sandbox --bench 600 --port "$port" > "$d/host.log" 2>&1 &
    hp=$!
    for i in $(seq 300); do grep -qa "world ready" "$d/host.log" && break; kill -0 "$hp" 2>/dev/null || break; sleep 1; done
    sleep 20
    echo "PROBE sample $s client start t=$(now) load $(cut -d' ' -f1-3 /proc/loadavg)"
    rm -f saves/mp_cache/client_probe.sav*
    RAYLIBGAME_JOIN_LINGER=25 RAYLIBGAME_JOIN_OTHERS=0 timeout 420 "$GAME" --join "127.0.0.1:$port" --name probe --bench 3 --test-join > "$d/client.log" 2>&1
    echo "PROBE sample $s client end rc=$? t=$(now) load $(cut -d' ' -f1-3 /proc/loadavg)"
    sleep 2
    kill "$hp" 2>/dev/null; wait "$hp" 2>/dev/null
    for side in host client; do
        echo "--- $side s$s"
        grep -aE "^PROBE (gap|drop|joinsynced|syncdone|firstinput|simtick)|world ready|World ready|joined as session| left|^bench: join|listening on port|^join: (synced|disconnected|joined|the player)|timed out" "$d/$side.log" | cut -c1-600 > "$d/$side.probe"
        cat "$d/$side.probe"
    done
done
