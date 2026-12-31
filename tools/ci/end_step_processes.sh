#!/bin/bash
# (#5453) A step's timeout leaves its game processes running into the later steps. The step sets RAYLIBGAME_STEP_MARK=<mark>
# in its env; the step after it runs this. It ends the processes with that mark in their environment (never by name).
#   tools/ci/end_step_processes.sh <mark>
# Linux only (/proc). One kill call for all of them, so a step's subshell cannot run on after its game process died.
set -u
mark=${1:?usage: end_step_processes.sh <mark>}
pids=()
for f in /proc/[0-9]*/environ; do
    if grep -qzxF "RAYLIBGAME_STEP_MARK=$mark" "$f" 2> /dev/null; then
        p=${f#/proc/}; p=${p%/environ}
        [ "$p" = "$$" ] || pids+=("$p")
    fi
done
[ ${#pids[@]} -gt 0 ] || exit 0
echo "::warning::$mark: ${#pids[@]} processes were still running after the step; ending them"
kill -KILL "${pids[@]}" 2> /dev/null
exit 0
