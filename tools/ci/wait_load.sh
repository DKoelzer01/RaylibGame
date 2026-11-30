#!/bin/bash
# (#2720) Wait until the machine has cores to spare, then run the command. test_join runs a host and three clients at
# once inside a runner container capped at 4 CPUs (cpu weight 59; the sandbox containers have 174 and 6 CPUs, #2726);
# with the machine's 12 cores busy, the host froze for 15 s in its handshake step and alice and bob gave up joining.
#
#   tools/ci/wait_load.sh MAX_CORES [WAIT_S] -- command args...
#
# MAX_CORES: how many of the machine's cores may be busy (every priority: user + nice + system, from /proc/stat over
# 5 s) when the command starts. Niced builds count: the containers' cpu weights decide between them, not nice.
# load1 is not the gate: it counts runnable threads, not cores in use. WAIT_S (default 600): if the machine is still busy
# by then, the command runs anyway, and the step summary says so. Where there is no /proc/stat (Windows), it runs at once.
set -u
max=${1:-}; shift
wait=600
if [ "${1:-}" != "--" ]; then wait=$1; shift; fi
[ "${1:-}" = "--" ] && shift
[[ "$max" =~ ^[0-9]+([.][0-9]+)?$ ]] || { echo "usage: wait_load.sh MAX_CORES [WAIT_S] -- cmd..." >&2; exit 2; }
# cores busy over the last 5 s (the aggregate "cpu" line: user nice system idle iowait irq softirq steal)
busyCores() {
    local a b
    a=$(grep '^cpu ' /proc/stat); sleep 5; b=$(grep '^cpu ' /proc/stat)
    echo "$a" "$b" | awk -v n="$(nproc --all 2> /dev/null || echo 1)" '{
        busy = ($13 - $2) + ($14 - $3) + ($15 - $4) + ($18 - $7) + ($19 - $8)
        total = 0; for (i = 13; i <= 20; i++) total += $i; for (i = 2; i <= 9; i++) total -= $i
        printf "%.1f", (total > 0 ? n * busy / total : 0) }'
}
if [ -r /proc/stat ] && [ -r /proc/loadavg ]; then
    t0=$SECONDS
    while :; do
        busy=$(busyCores); load=$(cut -d' ' -f1 /proc/loadavg)
        awk -v b="$busy" -v m="$max" 'BEGIN { exit !(b < m) }' && { msg="load wait: $busy cores busy (< $max; load1 $load) after $((SECONDS - t0)) s"; break; }
        [ $((SECONDS - t0)) -ge "$wait" ] && { msg="load wait: still $busy cores busy (>= $max; load1 $load) after $wait s: running anyway"; break; }
        sleep 5
    done
    echo "$msg ($(date -u +%H:%M:%S))" >&2
    [ -n "${GITHUB_STEP_SUMMARY:-}" ] && echo "$msg ($(date -u +%H:%M:%S))" >> "$GITHUB_STEP_SUMMARY"
fi
"$@"
