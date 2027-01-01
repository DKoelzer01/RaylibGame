#!/bin/bash
# Contraption chunks 1-2 end to end (#5967): a --host server and two --join clients in separate processes.
#   1. bob drives the piston and bearing and tries to take the (moving) piston: the removal must be refused
#      and the piston must stay in the plot;
#   2. carol joins mid-move (RAYLIBGAME_CONTRACTION_WALK=1 walks into the moving load) and must see the same
#      final plot types as the host and bob.
# Needs a GNS build: EXE (default build/gns/bin/game.exe). PORT (default 27962). Prints
# "=== test_contraption_2proc: PASS|FAIL". Capped by the timeouts below (host 900 s bench, clients 400 s).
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

# Client 1 (bob): drives both drives, then attempts the piston removal while it moves.
timeout 400 "$exe" --join "127.0.0.1:$port" --name bob --bench 120 --test-contraption > "$tmp/bob.log" 2>&1 &
bp=$!
# Start carol only once bob has seen a lift (landed 0), so she joins while the move is still in progress (240 s deadline from bob's start).
stage_start=$(date +%s)
while (( $(date +%s) - stage_start <= 240 )) && ! grep -q "contraption: client.*landed 0" "$tmp/bob.log" 2>/dev/null && kill -0 "$bp" 2>/dev/null; do sleep 1; done
if ! grep -q "contraption: client.*landed 0" "$tmp/bob.log" 2>/dev/null; then
    echo "test_contraption_2proc: bob never saw a lift (landed 0) -> FAIL"
    kill "$bp" 2>/dev/null; wait "$bp" 2>/dev/null
    kill "$hp" 2>/dev/null; wait "$hp" 2>/dev/null
    echo "=== test_contraption_2proc: FAIL (${SECONDS} s; logs in $tmp)"
    exit 1
fi
# Remember how much of the host log predates carol: a mid-move host line after this point proves the move
# was still in progress when she started.
carol_start_line=$(wc -l < "$tmp/host.log" 2>/dev/null || echo 0)

# Client 2 (carol): same flags, but walks into the moving load.
RAYLIBGAME_CONTRACTION_WALK=1 timeout 400 "$exe" --join "127.0.0.1:$port" --name carol --bench 120 --test-contraption > "$tmp/carol.log" 2>&1 &
cp=$!
# Wait for both clients (500 s deadline from carol's start), then stop the host.
stage_start=$(date +%s)
while (( $(date +%s) - stage_start <= 500 )) && { kill -0 "$bp" 2>/dev/null || kill -0 "$cp" 2>/dev/null; }; do sleep 1; done
kill "$bp" 2>/dev/null; kill "$cp" 2>/dev/null
wait "$bp" 2>/dev/null; wait "$cp" 2>/dev/null
kill "$hp" 2>/dev/null; wait "$hp" 2>/dev/null

# (0) Host assembled both drives.
grep -q "contraption: host assemble piston ok" "$tmp/host.log" || { echo "host: no assemble piston ok line"; ok=0; }
grep -q "contraption: host assemble bearing ok" "$tmp/host.log" || { echo "host: no assemble bearing ok line"; ok=0; }
# (1) Host and bob each saw both drives land: piston (anchor 0) and bearing (anchor 3), the placement order.
for log in host bob; do
    grep -q "contraption:.*anchor 0 .*landed 1" "$tmp/$log.log" || { echo "$log: no piston-anchor (0) landed 1 line"; ok=0; }
    grep -q "contraption:.*anchor 3 .*landed 1" "$tmp/$log.log" || { echo "$log: no bearing-anchor (3) landed 1 line"; ok=0; }
done
# (2) Carol saw a lift (landed 0) and a landing (landed 1).
grep -q "contraption: client.*landed 0" "$tmp/carol.log" || { echo "carol: no lift (landed 0) line"; ok=0; }
grep -q "contraption: client.*landed 1" "$tmp/carol.log" || { echo "carol: no landed 1 line"; ok=0; }
# Carol must have joined mid-move: a host line after her start with 0 < progress < that anchor's final progress.
host_final="$(grep "contraption: host final" "$tmp/host.log" | tail -1)"
host_piston_type="$(echo "$host_final" | grep -o 'piston [0-9-]*' | cut -d' ' -f2)"
host_bearing_type="$(echo "$host_final" | grep -o 'bearing [0-9-]*' | cut -d' ' -f2)"
[ -n "${host_piston_type:-}" ] && [ -n "${host_bearing_type:-}" ] || { echo "host: no final piston/bearing types"; ok=0; }
mid_move=0
if [ -n "${host_piston_type:-}" ]; then
    # Final progress per anchor: the progress on its landed 1 line.
    while read -r anchor final_progress; do
        [ -n "${anchor:-}" ] && [ -n "${final_progress:-}" ] || continue
        if tail -n +"$((carol_start_line + 1))" "$tmp/host.log" 2>/dev/null | grep "contraption: host" | grep "anchor $anchor " | awk -v fp="$final_progress" '$0 ~ /landed 0/ && $0 ~ /progress [1-9]/ { for (i=1;i<=NF;i++) if ($i=="progress") p=$(i+1)+0; if (p>0 && p<fp) found=1 } END { exit(found?0:1) }'; then mid_move=1; fi
    done <<EOF
$(grep "contraption: host" "$tmp/host.log" | grep "landed 1" | awk '{ for (i=1;i<=NF;i++) { if ($i=="anchor") a=$(i+1); if ($i=="progress") p=$(i+1) } print a, p }' | sort -u)
EOF
fi
[ "$mid_move" = 1 ] || { echo "carol: no mid-move host line (progress < final) after she started"; ok=0; }
# (3) Bob sent a removal, it was refused, and the piston (index 0) is still there in his final plot.
grep -q "contraption: client removal sent" "$tmp/bob.log" || { echo "bob: no removal sent line"; ok=0; }
grep -q "contraption: client removal sent" "$tmp/carol.log" && { echo "carol: removal sent (must observe only)"; ok=0; }
grep -q "contraption: client removal refused" "$tmp/bob.log" || { echo "bob: no removal-refused line"; ok=0; }
if [ -n "${host_piston_type:-}" ]; then
    grep -q "contraption: client part 0 type $host_piston_type" "$tmp/bob.log" || { echo "bob: piston type $host_piston_type missing at part 0 in final plot"; ok=0; }
fi
# (4) Final types match: each client's part list has the host's piston/bearing types at the same indices.
part_index() { # $1=log $2=type -> first index with that type, empty if none
    grep "contraption: client part" "$1" 2>/dev/null | awk -v t="$2" '$6==t { print $4; exit }'
}
if [ -n "${host_piston_type:-}" ] && [ -n "${host_bearing_type:-}" ]; then
    bob_piston_idx="$(part_index "$tmp/bob.log" "$host_piston_type")"
    carol_piston_idx="$(part_index "$tmp/carol.log" "$host_piston_type")"
    bob_bearing_idx="$(part_index "$tmp/bob.log" "$host_bearing_type")"
    carol_bearing_idx="$(part_index "$tmp/carol.log" "$host_bearing_type")"
    [ -n "$bob_piston_idx" ] && [ "$bob_piston_idx" = "$carol_piston_idx" ] || { echo "piston type $host_piston_type at index '$bob_piston_idx' (bob) vs '$carol_piston_idx' (carol)"; ok=0; }
    [ -n "$bob_bearing_idx" ] && [ "$bob_bearing_idx" = "$carol_bearing_idx" ] || { echo "bearing type $host_bearing_type at index '$bob_bearing_idx' (bob) vs '$carol_bearing_idx' (carol)"; ok=0; }
fi
# (5) Nothing dropped, and no refusal except bob's expected removal-refused line.
for log in host bob carol; do
    grep -q "contraption: dropped" "$tmp/$log.log" && { echo "$log: contraption dropped"; ok=0; }
done
for log in host carol; do
    grep -qi "refus" "$tmp/$log.log" && { echo "$log: unexpected refusal"; ok=0; }
done
grep -i "refus" "$tmp/bob.log" 2>/dev/null | grep -vq "contraption: client removal refused" && { echo "bob: refusal other than removal-refused"; ok=0; }

echo "=== test_contraption_2proc: $([ $ok = 1 ] && echo PASS || echo FAIL) (${SECONDS} s; logs in $tmp)"
[ $ok = 1 ]
