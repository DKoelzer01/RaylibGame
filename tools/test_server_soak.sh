#!/bin/bash
# Server soak over sim hours (#2735): a dedicated --server on seed 42 (the planet, not --sandbox) runs one sim step a frame
# at SOAK_SPEED x real time (--soak-steps 8: clients predicting at real time can't follow an uncapped server; 0 = uncapped),
# with a forced meteor shower every 150 sim s, and must not get slower or grow. A step's cost is its frame's work, before
# the frame cap's wait. At 8x, 12 minutes of wall time are 96 sim minutes, not 4 sim hours. One bot process
# (keeper: --join --bots 1, two connections) stays for the whole run, so the showers have someone to land by and the
# server never pauses; a second (visitor) joins at sim minute 60 (or a third of the wall budget), walks for VISIT_SECONDS and leaves (the join and leave
# path). The client bots only walk: none places parts (the bot code has no build action; --test-net-build is in-process).
# The run ends at 4 sim hours or SOAK_WALL seconds (720) after the soak starts. From the server's "soak: sim minute N" lines
# (every 5 sim minutes, from the first connection):
#   - the mean step of the last 30 sim minutes < 1.5 x the first 30 (the first window is the warm-up, not judged; a run
#     shorter than 65 sim minutes compares its first and last halves);
#   - RSS growth (last line - first line) < 100 MB;
#   - no 5-minute window's worst frame over 100 ms unless a meteor came down in it ("events: meteor N came down").
# Needs a GNS build: EXE (default build/gns/bin/game.exe). PORT (27991). EROSION_CACHE: seed 42's bake (as test_join.sh).
# Prints "=== test_server_soak: PASS|FAIL" and exits 0 on PASS. The whole run is capped at 15 minutes.
set -u
if [ -z "${SOAK_CAPPED:-}" ]; then SOAK_CAPPED=1 exec timeout 900 bash "$0" "$@"; fi
here="$(cd "$(dirname "$0")/.." && pwd)"
exe="${EXE:-$here/build/gns/bin/game.exe}"
port="${PORT:-27991}"
wall="${SOAK_WALL:-720}"
speed="${SOAK_SPEED:-8}"
visit="${VISIT_SECONDS:-90}"
tmp="$(mktemp -d)"
win="$(cygpath -m "$tmp" 2>/dev/null || echo "$tmp")"
cd "$here"
SECONDS=0
mkdir -p "$tmp/world"
cat > "$tmp/server.cfg" <<EOF
# test_server_soak.sh (#2735)
save = $win/world/world.sav
port = $port
max_players = 8
autosave_minutes = 0
seed = 42
log = $win/server.log
idle_pause_seconds = 0
EOF
cache="${EROSION_CACHE:-saves/bench.sav.erosion}"
if [ -f "$cache" ]; then cp "$cache" "$tmp/world/world.sav.erosion"; echo "test_server_soak: the server starts from the erosion bake $cache"
else echo "test_server_soak: no erosion bake at $cache: the server bakes from cold"; fi
log="$tmp/server.out"
# The console's stdin: "stop" (a clean shutdown) once $tmp/stop exists.
( until [ -f "$tmp/stop" ]; do sleep 1; done; echo stop ) | "$exe" --server "$win/server.cfg" --soak-steps "$speed" --force-showers 150 > "$log" 2>&1 &
sp=$!
pids=()
# Every 5 s: seconds since the start, the load, the container's memory (cgroup v2: used MB / limit) and CPU throttling, and
# each game process's RSS (MB). (#2735 run 8: a 51 s server frame while the visitor's client loaded, which no budget saw:
# memory pressure or a starved container?)
comm=$(basename "$exe" | cut -c1-15)
( cg=/sys/fs/cgroup
  until [ -f "$tmp/stop" ]; do
      line="t $SECONDS load $(cut -d' ' -f1 /proc/loadavg)"
      [ -f $cg/memory.current ] && line="$line mem $(( $(cat $cg/memory.current) / 1048576 ))/$(awk '{ print ($1 == "max") ? "max" : int($1 / 1048576) }' $cg/memory.max) MB $(awk '$1 == "high" || $1 == "max" || $1 == "oom_kill" { printf "%s=%s ", $1, $2 }' $cg/memory.events 2>/dev/null)"
      [ -f $cg/cpu.stat ] && line="$line $(awk '$1 == "nr_throttled" || $1 == "throttled_usec" { printf "%s=%s ", $1, $2 }' $cg/cpu.stat)"
      for d in /proc/[0-9]*; do [ "$(cat $d/comm 2>/dev/null)" = "$comm" ] && line="$line rss$(basename $d)=$(awk '/^VmRSS/ { print int($2 / 1024) }' $d/status 2>/dev/null)"; done
      echo "$line" >> "$tmp/mem.txt"; sleep 5
  done ) &
cleanup() { touch "$tmp/stop"; for p in "${pids[@]}"; do kill "$p" 2>/dev/null; done; }
trap cleanup EXIT
until grep -q "server: ready" "$log" 2>/dev/null || ! kill -0 "$sp" 2>/dev/null || [ $SECONDS -gt 400 ]; do sleep 2; done
if ! grep -q "server: ready" "$log"; then
    echo "test_server_soak: the server never got ready ($(tail -1 "$log")) -> FAIL"; echo "=== test_server_soak: FAIL ($tmp)"; exit 1
fi
# "server: ready" comes before the world is built; a Hello while it builds waits past the client's 10 s connect timeout
# (run 4: the keeper gave up with "no answer"). The world is up when its loading screen ends, and a join is answered at
# once after the fingerprint's samples are taken (on a worker; #2735 runs 6-7: 28-46 s in the -O1 sandbox).
until grep -q "World ready in\|the loading screen ended" "$log" 2>/dev/null || ! kill -0 "$sp" 2>/dev/null || [ $SECONDS -gt 400 ]; do sleep 2; done
until grep -q "the world fingerprint's samples took" "$log" 2>/dev/null || ! kill -0 "$sp" 2>/dev/null || [ $SECONDS -gt 400 ]; do sleep 2; done
echo "test_server_soak: server ready after ${SECONDS} s"
mkdir -p saves/mp_cache
# Each bot process its own player id (one install's id is shared: the visitor came back as the keeper's "reconnect")
RAYLIBGAME_PLAYER_UUID=00000000-0000-4000-8000-00000000c001 \
    timeout 880 "$exe" --join "127.0.0.1:$port" --name keeper --bots 1 --soak 860 > "$tmp/keeper.log" 2>&1 &
pids+=($!)
until grep -q "^soak: one sim step" "$log" 2>/dev/null || ! kill -0 "$sp" 2>/dev/null || [ $SECONDS -gt 600 ]; do sleep 2; done
if ! grep -q "^soak: one sim step" "$log"; then
    echo "test_server_soak: the soak never started (no connection? keeper: $(tail -1 "$tmp/keeper.log")) -> FAIL"; echo "=== test_server_soak: FAIL ($tmp)"; exit 1
fi
t0=$SECONDS
budget=$wall; [ $((t0 + budget)) -gt 840 ] && budget=$((840 - t0)) # leave time for the stop and the report
echo "test_server_soak: soak started after ${t0} s; at most ${budget} s of wall time or 240 sim minutes"
minute() { grep -o "^soak: sim minute [0-9]*" "$log" | tail -1 | grep -o "[0-9]*$"; }
visitor=""
while kill -0 "$sp" 2>/dev/null && [ $((SECONDS - t0)) -lt "$budget" ]; do
    m=$(minute); m=${m:-0}
    [ "$m" -ge 240 ] && break
    if [ -z "$visitor" ] && { [ "$m" -ge 60 ] || [ $((SECONDS - t0)) -ge $((budget / 3)) ]; }; then # gone well before the last window
        RAYLIBGAME_PLAYER_UUID=00000000-0000-4000-8000-00000000c002 timeout $((visit + 300)) "$exe" --join "127.0.0.1:$port" --name visitor --bots 1 --soak "$visit" > "$tmp/visitor.log" 2>&1 &
        visitor=$!; pids+=($visitor)
        echo "test_server_soak: the visitor joins at sim minute $m (wall $((SECONDS - t0)) s)"
    fi
    sleep 2
done
echo "test_server_soak: ending at sim minute $(minute) after $((SECONDS - t0)) s of soak"
touch "$tmp/stop"
for i in $(seq 60); do kill -0 "$sp" 2>/dev/null || break; sleep 1; done
kill "$sp" 2>/dev/null
for p in "${pids[@]}"; do kill "$p" 2>/dev/null; done
wait 2>/dev/null
grep -hE "^soak: |^server: WARNING|^server: the simulation" "$log"
echo "test_server_soak: meteors down $(grep -c "^events: meteor [0-9]* came down" "$log"), burnt up $(grep -c "^events: meteor [0-9]* burns up" "$log"), into water $(grep -c "^events: meteor [0-9]* fell into water" "$log")"
grep -h "^events: meteor [0-9]* burns up" "$log" | head -3
grep -h "joined as session\|left\|fingerprint's samples\|budget: host" "$log" | sed 's/^/server: /' | head -10
# The container around each frame over 2 s (the server's wall clock starts with this script, near enough), and its peak.
for w in $(awk '/^soak: a [0-9]+ ms frame/ && $3 > 2000 { for (i = 1; i <= NF; i++) if ($i == "(wall") print int($(i+1)) }' "$log"); do
    awk -v w="$w" '$2 >= w - 75 && $2 <= w + 15' "$tmp/mem.txt" 2>/dev/null | sed "s/^/container near wall $w s: /"
done
[ -f "$tmp/mem.txt" ] && awk '{ for (i = 1; i <= NF; i++) if ($i == "mem") { split($(i+1), a, "/"); if (a[1] + 0 > peak) { peak = a[1] + 0; at = $0 } } } END { if (peak) print "container: peak memory at: " at }' "$tmp/mem.txt"
grep -h "^bench: mp-soak: [0-9]" "$tmp/keeper.log" "$tmp/visitor.log" 2>/dev/null
for c in keeper visitor; do # what each bot process said (joins, the bots' start, failures)
    [ -f "$tmp/$c.log" ] && grep -h "^join:\|^bench: mp\|timed out\|rejected\|FAIL" "$tmp/$c.log" | grep -v "^join: synced" | tail -6 | sed "s/^/$c: /"
done
# (DIAGNOSTIC) The main thread's stacks in slow frames (main.cpp's watchdog), resolved to function and file:line.
if grep -q "^soak: the main thread's stack" "$log"; then
    awk '/^soak: the main thread.s stack/ { n++; print "--- stack " n; next }
         n && /\[0x[0-9a-f]+\]$/ { s = $0; sub(/^[^(]*\(/, "", s); sub(/\).*$/, "", s); print s }' "$log" |
    while read -r a; do
        case "$a" in
            ---*) echo "$a";;
            +0x*) addr2line -f -C -p -e "$exe" "${a#+}" 2>/dev/null | cut -c1-200 | sed 's/^/  /';;
            *) echo "  $a" | cut -c1-200;;
        esac
    done | head -150
fi
# A cold bake made here: keep it at EROSION_CACHE for the next run (the sandbox's work tree is cleaned each job).
if [ -n "${EROSION_CACHE:-}" ] && [ ! -f "$EROSION_CACHE" ] && [ -f "$tmp/world/world.sav.erosion" ]; then
    mkdir -p "$(dirname "$EROSION_CACHE")" && cp "$tmp/world/world.sav.erosion" "$EROSION_CACHE" && echo "test_server_soak: kept the bake at $EROSION_CACHE"
fi
# The windows: minute, mean ms, max ms, RSS MB, and whether a meteor came down in it (an impact line before its soak line).
awk '/^events: meteor [0-9]+ came down/ { hit = 1 }
     /^soak: sim minute/ { for (i = 1; i <= NF; i++) { if ($i == "minute") m = $(i+1) + 0; if ($i == "ms" && $(i+1) == "a") mean = $(i-1); if ($i == "max") mx = $(i+1); if ($i == "RSS") rss = $(i+1) }
                           print m, mean, mx, rss, hit; hit = 0 }' "$log" > "$tmp/windows.txt"
# The first window is the warm-up (the keeper's bots join and sync, its terrain streams in): reported, not judged.
sed 1d "$tmp/windows.txt" > "$tmp/judged.txt"
n=$(wc -l < "$tmp/judged.txt")
k=$((n / 2)); [ $k -gt 6 ] && k=6 # the first and last 30 sim minutes, or halves of a shorter run
ok=1
if [ "$n" -lt 4 ]; then
    echo "test_server_soak: only $n windows after the warm-up (5 sim minutes each): needs 4 to compare a first and last part -> FAIL"; ok=0
else
    [ $k -lt 6 ] && echo "test_server_soak: a short run ($n windows after the warm-up): comparing the first and last $((k * 5)) sim minutes, not 30"
    first=$(head -$k "$tmp/judged.txt" | awk '{ s += $2 } END { printf "%.3f", s / NR }')
    last=$(tail -$k "$tmp/judged.txt" | awk '{ s += $2 } END { printf "%.3f", s / NR }')
    span="sim minutes $(head -1 "$tmp/judged.txt" | cut -d' ' -f1)-$(tail -1 "$tmp/judged.txt" | cut -d' ' -f1)"
    if awk -v a="$first" -v b="$last" 'BEGIN { exit !(b < 1.5 * a) }'; then r=PASS; else r=FAIL; ok=0; fi
    echo "test_server_soak: step cost: first $((k * 5)) sim minutes $first ms, last $((k * 5)) $last ms ($(awk -v a="$first" -v b="$last" 'BEGIN { printf "%.2f", b / a }')x, limit 1.5x; $span) -> $r"
    rss0=$(head -1 "$tmp/judged.txt" | cut -d' ' -f4); rss1=$(tail -1 "$tmp/judged.txt" | cut -d' ' -f4)
    if [ $((rss1 - rss0)) -lt 100 ]; then r=PASS; else r=FAIL; ok=0; fi
    echo "test_server_soak: RSS $rss0 MB -> $rss1 MB ($((rss1 - rss0)) MB, limit 100) -> $r"
    # Each frame over 100 ms is its own line (main.cpp). Over 2 s fails anywhere, the warm-up included (clients time out); after
    # the warm-up, one with over 100 ms of main-thread CPU fails unless a meteorite came down within a sim second (60 ticks)
    # before it. (An impact elsewhere in the same 5-minute window excused a 51 s frame in run 8: a false pass.) CPU, not wall
    # time, for the 100 ms rule: on a loaded machine (deweyserver at load 37, run 11) frames of 100-220 ms spent 5-30 ms of
    # CPU: waiting for a core, not the server's work.
    slow=$(awk '/^soak: sim minute/ { judged = 1 }
        /^soak: a [0-9]+ ms frame/ { ms = $3 + 0; tick = $8 + 0; imp = -1; cpu = ms
            for (i = 1; i <= NF; i++) { if ($i == "impact") imp = $(i+1) + 0; if ($i == "CPU") cpu = $(i+1) + 0 }
            near = imp >= 0 && imp <= 60
            if (ms > 2000 || (judged && cpu > 100 && !near)) printf "%s%d ms (%d ms CPU) at tick %d%s", (c++ ? ", " : ""), ms, cpu, tick, (near ? " (an impact " imp " ticks before)" : "")
            else if (near) e++ }
        END { if (e) printf "|%d", e }' "$log")
    exempt=${slow##*|}; [ "$exempt" = "$slow" ] && exempt=0; slow=${slow%|*}
    if [ -z "$slow" ]; then r=PASS; else r=FAIL; ok=0; fi
    echo "test_server_soak: frames over 100 ms (over 2 s anywhere; after the warm-up, over 100 ms of CPU not within 60 ticks of an impact): ${slow:-none} ($exempt excused by an impact) -> $r"
fi
# The players: the keeper joined and stayed (no timeout), the visitor joined. A server nobody could stay on proves nothing.
for c in keeper visitor; do
    if ! grep -q "^join: joined" "$tmp/$c.log" 2>/dev/null; then echo "test_server_soak: the $c never joined -> FAIL"; ok=0
    elif grep -q "^join: disconnected (timed out)\|^join: could not join" "$tmp/$c.log"; then echo "test_server_soak: the $c timed out -> FAIL"; ok=0
    else echo "test_server_soak: the $c joined and stayed -> PASS"; fi
done
# SOAK_KEEP=<dir>: a copy of the logs where they outlive this run's folder (the sandbox cleans its work tree).
if [ -n "${SOAK_KEEP:-}" ]; then rm -rf "$SOAK_KEEP"; mkdir -p "$SOAK_KEEP" && cp "$tmp"/*.log "$tmp"/*.out "$tmp"/*.txt "$SOAK_KEEP"/ 2>/dev/null; tmp="$SOAK_KEEP"; fi
echo "=== test_server_soak: $([ $ok -eq 1 ] && echo PASS || echo FAIL) (logs in $tmp)"
[ $ok -eq 1 ]
