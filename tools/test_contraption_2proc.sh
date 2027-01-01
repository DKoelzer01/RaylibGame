#!/bin/bash
# Contraptions with three real game processes (#5967): a --host server and two --join clients.
#   1. bob is in first: the host then drives the piston (extends) and the bearing (turns); bob tries to remove the
#      turning bearing, which must be refused;
#   2. carol joins while the bearing turns: she must get the lifted body, then both landings (the host reverses the
#      piston once she is synced and stops the bearing 45 s of sim time later);
#   3. the host's and both clients' final part lists (index and type) must be the same.
# Needs a GNS build: EXE (default build/gns/bin/game.exe). PORT (default 27962). Prints
# "=== test_contraption_2proc: PASS|FAIL". Capped by the timeouts below (host 900 s bench, clients 800 s).
set -u
here="$(cd "$(dirname "$0")/.." && pwd)"
exe="${EXE:-$here/build/gns/bin/game.exe}"
port="${PORT:-27962}"
tmp="$(mktemp -d)"
cd "$here"
SECONDS=0

if [ ! -x "$exe" ]; then
    echo "=== test_contraption_2proc: SKIP (no GNS build at $exe)"
    exit 0
fi

ok=1
# On a FAIL the logs' contraption lines go to stdout too (a sandbox's /tmp is gone afterwards).
show_logs() {
    for log in host bob carol; do
        echo "--- $log.log"
        grep -E "contraption|refus|joined|synced|disconnect" "$tmp/$log.log" 2>/dev/null | grep -v "budget: contraption" | awk '/contraption: (host|client) body/ { n++; if (n % 100 != 1 && !/landed 1/) next } { print }' | head -40
        echo "(last lines)"; grep -v "budget: " "$tmp/$log.log" 2>/dev/null | tail -8
    done
}
"$exe" --host "$tmp/host.sav" --seed 42 --bench 900 --port "$port" --test-contraption > "$tmp/host.log" 2>&1 &
hp=$!
# Host readiness: the socket must be listening before any client joins (300 s deadline from host start).
stage_start=$(date +%s)
while (( $(date +%s) - stage_start <= 300 )) && ! grep -q "listening on port" "$tmp/host.log" 2>/dev/null && kill -0 "$hp" 2>/dev/null; do sleep 1; done
if ! grep -q "listening on port" "$tmp/host.log" 2>/dev/null; then
    echo "test_contraption_2proc: the host never listened -> FAIL"
    kill "$hp" 2>/dev/null; wait "$hp" 2>/dev/null
    echo "=== test_contraption_2proc: FAIL (${SECONDS} s; logs in $tmp)"
    exit 1
fi
echo "test_contraption_2proc: host up after ${SECONDS} s ($tmp)"

# Client 1 (bob): once he is synced the host drives; he attempts the bearing removal while it turns.
timeout 800 "$exe" --join "127.0.0.1:$port" --name bob --bench 600 --test-contraption > "$tmp/bob.log" 2>&1 &
bp=$!
# Start carol only once bob has seen a lift (landed 0), so she joins while the move is still in progress (350 s deadline from bob's start).
stage_start=$(date +%s)
while (( $(date +%s) - stage_start <= 350 )) && ! grep -q "contraption: client.*landed 0" "$tmp/bob.log" 2>/dev/null && kill -0 "$bp" 2>/dev/null; do sleep 1; done
if ! grep -q "contraption: client.*landed 0" "$tmp/bob.log" 2>/dev/null; then
    echo "test_contraption_2proc: bob never saw a lift (landed 0) -> FAIL"
    kill "$bp" 2>/dev/null; wait "$bp" 2>/dev/null
    kill "$hp" 2>/dev/null; wait "$hp" 2>/dev/null
    : > "$tmp/carol.log"; show_logs
    echo "=== test_contraption_2proc: FAIL (${SECONDS} s; logs in $tmp)"
    exit 1
fi
# Remember how much of the host log predates carol: a turning line after this point proves the move was still on.
carol_start_line=$(wc -l < "$tmp/host.log" 2>/dev/null || echo 0)

# Client 2 (carol): same flags; her name makes her observe only.
timeout 800 "$exe" --join "127.0.0.1:$port" --name carol --bench 600 --test-contraption > "$tmp/carol.log" 2>&1 &
cp=$!
# Wait until the host and both clients have printed their final parts (450 s from carol's start), then stop them all.
finals() {
    grep -q "contraption: host final" "$tmp/host.log" && grep -q "contraption: client final" "$tmp/bob.log" &&
        grep -q "contraption: client final" "$tmp/carol.log"
}
stage_start=$(date +%s)
while (( $(date +%s) - stage_start <= 450 )) && ! finals && { kill -0 "$bp" 2>/dev/null || kill -0 "$cp" 2>/dev/null; }; do sleep 1; done
sleep 2
kill "$bp" 2>/dev/null; kill "$cp" 2>/dev/null
wait "$bp" 2>/dev/null; wait "$cp" 2>/dev/null
kill "$hp" 2>/dev/null; wait "$hp" 2>/dev/null

# (0) Host assembled both drives.
grep -q "contraption: host assemble piston ok" "$tmp/host.log" || { echo "host: no assemble piston ok line"; ok=0; }
grep -q "contraption: host assemble bearing ok" "$tmp/host.log" || { echo "host: no assemble bearing ok line"; ok=0; }
# (1) Host and both clients saw both drives land: piston (anchor 0) and bearing (anchor 3), the placement order.
grep -q "contraption: host .*anchor 0 .*landed 1" "$tmp/host.log" || { echo "host: no piston-anchor (0) landed 1 line"; ok=0; }
grep -q "contraption: host .*anchor 3 .*landed 1" "$tmp/host.log" || { echo "host: no bearing-anchor (3) landed 1 line"; ok=0; }
for log in bob carol; do
    for anchor in 0 3; do
        grep -Eq "contraption: client body .* anchor $anchor .*landed 0 parts [1-9]" "$tmp/$log.log" || { echo "$log: never got the lifted body of anchor $anchor"; ok=0; }
        grep -q "contraption: client body .* anchor $anchor .*landed 1" "$tmp/$log.log" || { echo "$log: no landing of anchor $anchor"; ok=0; }
    done
done
# (2) The bearing was still turning (state 3) after carol started: she joined while a load moved.
tail -n +"$((carol_start_line + 1))" "$tmp/host.log" | grep -q "contraption: host body .* anchor 3 state 3 " || { echo "carol: the bearing was not turning after she started"; ok=0; }
# (3) Bob sent a removal and it was refused; the drives are still at their indices on the host.
grep -q "contraption: client removal sent" "$tmp/bob.log" || { echo "bob: no removal sent line"; ok=0; }
grep -q "contraption: client removal sent" "$tmp/carol.log" && { echo "carol: removal sent (must observe only)"; ok=0; }
# why 4 = NetPartRefusal::Blocked (the drive holds a load); 1 would be out of reach.
grep -q "contraption: client removal refused 1 why 4$" "$tmp/bob.log" || { echo "bob: the removal was not refused as blocked (why 4)"; ok=0; }
grep -q "contraption: host final plot [0-9]* piston 0 bearing 3" "$tmp/host.log" || { echo "host: no final line with piston 0 and bearing 3"; ok=0; }
# (4) Each client's final part list (index, type) is the host's.
parts() { sed -n "s/^contraption: $2 part \([0-9]*\) type \([0-9]*\).*/\1 \2/p" "$1" 2>/dev/null; }
host_parts="$(parts "$tmp/host.log" host)"
[ -n "$host_parts" ] || { echo "host: no final part list"; ok=0; }
for log in bob carol; do
    client_parts="$(parts "$tmp/$log.log" client)"
    [ "$client_parts" = "$host_parts" ] || { echo "$log: final parts differ from the host's: [$(echo $client_parts)] vs [$(echo $host_parts)]"; ok=0; }
done
# (5) Nothing dropped, and no refusal except bob's expected removal-refused line.
for log in host bob carol; do
    grep -q "contraption: dropped" "$tmp/$log.log" && { echo "$log: contraption dropped"; ok=0; }
done
# No other refusal or unread message (the transport's own counters of refused sends at shutdown are not ones).
for log in host bob carol; do
    grep -Ei "refus|unknown message|unread" "$tmp/$log.log" | grep -Ev "0 refused sends|the transport refused a |refused sends so far|contraption: client removal refused|host: part request [0-9]+ refused: something is in the way" && { echo "$log: unexpected refusal (above)"; ok=0; }
done

[ $ok = 1 ] || show_logs
echo "=== test_contraption_2proc: $([ $ok = 1 ] && echo PASS || echo FAIL) (${SECONDS} s; logs in $tmp)"
[ $ok = 1 ]
