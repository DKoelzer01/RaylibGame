#!/bin/bash
# (#3902) Runs a command in a session of its own and, after LIMIT_S, ends every process of that session: TERM, then KILL.
# A step's timeout-minutes left the game processes running into the later steps (12-20: 7920 s of scenario wall in a
# 7200 s step). A process group is not enough: the harness starts each scenario under `timeout`, which makes a group of
# its own; the session stays the same. Only processes of this session are signalled, by PID, never by name.
#
#   tools/ci/step_timeout.sh LIMIT_S -- command args...
#
# Exit: the command's code, or 124 when the limit ended it. STEP_KILL_GRACE_S (default 10): TERM to KILL.
set -u
limit=${1:-}; shift
[ "${1:-}" = "--" ] && shift
[[ "$limit" =~ ^[0-9]+$ ]] && [ $# -gt 0 ] || { echo "usage: step_timeout.sh LIMIT_S -- cmd..." >&2; exit 2; }
grace=${STEP_KILL_GRACE_S:-10}

# The PIDs of session $1 that still run (zombies left out). /proc/PID/stat after the ")" of the name: state ppid pgrp session.
session_pids() {
    local f s state ppid pgrp sess rest
    for f in /proc/[0-9]*/stat; do
        { read -r s < "$f"; } 2> /dev/null || continue
        read -r state ppid pgrp sess rest <<< "${s##*) }"
        [ "$sess" = "$1" ] && [ "$state" != Z ] && echo "${s%% *}"
    done
}
end_session() {
    local pids i
    pids=$(session_pids "$sid")
    [ -n "$pids" ] || return 0
    kill -TERM $pids 2> /dev/null
    for ((i = 0; i < grace; i++)); do
        sleep 1
        [ -n "$(session_pids "$sid")" ] || return 0
    done
    pids=$(session_pids "$sid")
    [ -n "$pids" ] && kill -KILL $pids 2> /dev/null
    return 0
}

# A background job of a script leads no process group, so setsid runs the command itself: $! is the new session's id.
setsid "$@" &
sid=$!
trap 'end_session; exit 130' INT
trap 'end_session; exit 143' TERM
end=$((SECONDS + limit))
while kill -0 "$sid" 2> /dev/null; do
    if [ $SECONDS -ge $end ]; then
        echo "step_timeout: $limit s reached; ending the processes of session $sid" >&2
        end_session
        wait "$sid" 2> /dev/null
        exit 124
    fi
    sleep 1
done
wait "$sid"
rc=$?
end_session # anything the command left behind
exit $rc
