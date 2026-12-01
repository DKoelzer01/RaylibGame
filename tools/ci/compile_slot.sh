#!/bin/bash
# (#2706) A machine-wide compile semaphore for deweyserver: the self-hosted runners, the build sandbox and code_worker
# each built at once on its own (11-30: up to six compiles on 12 cores, load 20-30, a PR's run 2-5 h). The host folder
# /home/claude/compile-slots holds slot1.lock .. slotN.lock (N = how many compiles may run at once: add or remove a file
# to change it) and is mounted at /compile-slots in each container. The command runs while holding one slot.
#
#   tools/ci/compile_slot.sh -- <command...>
#
# No folder or no slot files (the PC, hosted CI): runs the command at once. COMPILE_SLOTS: the folder;
# COMPILE_SLOT_WAIT: seconds to wait for a slot before building anyway (default 2700: 45 min).
set -u
[ "${1:-}" = -- ] && shift
dir="${COMPILE_SLOTS:-/compile-slots}"
waitMax="${COMPILE_SLOT_WAIT:-2700}"
slots=("$dir"/slot*.lock)
if [ ! -d "$dir" ] || [ ! -e "${slots[0]}" ] || ! command -v flock > /dev/null; then exec "$@"; fi
start=$SECONDS said=0
while :; do
    for s in "${slots[@]}"; do
        exec 8>> "$s" || continue
        if flock -n 8; then
            waited=$((SECONDS - start))
            [ $waited -gt 0 ] && echo "compile slot $(basename "$s" .lock) after ${waited} s waiting"
            "$@"
            rc=$?
            exec 8>&-
            exit $rc
        fi
        exec 8>&-
    done
    if [ $((SECONDS - start)) -ge "$waitMax" ]; then echo "compile slot: none free after ${waitMax} s: building anyway"; exec "$@"; fi
    [ $said = 0 ] && { echo "compile slot: all ${#slots[@]} in use (other builds on this machine): waiting"; said=1; }
    sleep 5
done
