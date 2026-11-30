#!/bin/bash
# (#2720) Wait until the machine's 1-minute load average is under MAX_LOAD, then run the command. test_join runs a host
# and three clients at once; on deweyserver (12 CPUs) with several runner jobs and sandbox builds going (load1 17 on
# average, up to 49) the host froze for 15 s in its handshake step and alice and bob gave up on their join.
#
#   tools/ci/wait_load.sh MAX_LOAD [WAIT_S] -- command args...
#
# WAIT_S (default 600): if the load is still high by then, the command runs anyway, and the step summary says so.
# Where there is no /proc/loadavg (Windows), it runs at once.
set -u
max=${1:-}; shift
wait=600
if [ "${1:-}" != "--" ]; then wait=$1; shift; fi
[ "${1:-}" = "--" ] && shift
[[ "$max" =~ ^[0-9]+([.][0-9]+)?$ ]] || { echo "usage: wait_load.sh MAX_LOAD [WAIT_S] -- cmd..." >&2; exit 2; }
if [ -r /proc/loadavg ]; then
    t0=$SECONDS
    while :; do
        load=$(cut -d' ' -f1 /proc/loadavg)
        awk -v l="$load" -v m="$max" 'BEGIN { exit !(l < m) }' && { msg="load wait: load1 $load < $max after $((SECONDS - t0)) s"; break; }
        [ $((SECONDS - t0)) -ge "$wait" ] && { msg="load wait: load1 still $load (>= $max) after $wait s: running anyway"; break; }
        sleep 10
    done
    echo "$msg ($(date -u +%H:%M:%S))" >&2
    [ -n "${GITHUB_STEP_SUMMARY:-}" ] && echo "$msg ($(date -u +%H:%M:%S))" >> "$GITHUB_STEP_SUMMARY"
fi
"$@"
