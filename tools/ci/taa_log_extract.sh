#!/bin/bash
# (#3519) Pull the TAA-resolve convergence and world-work lines out of a runner log.
#   bash tools/ci/taa_log_extract.sh <logfile>        exit 0 = parsed, 2 = no argument or missing file
if [ $# -ne 1 ] || [ ! -f "$1" ]; then
    echo "usage: bash tools/ci/taa_log_extract.sh <logfile>" >&2
    exit 2
fi
# One awk pass: the scenario prints convergence as "metric converged: worst ..." and the heartbeat/summary
# lines carry "held by world work"; print NR and the line so CI can quote the runner log.
awk '/scenario: metric converged: worst|held by world work/ {print NR": "$0}' "$1"
