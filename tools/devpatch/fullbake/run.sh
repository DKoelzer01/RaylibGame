#!/bin/sh
# Inside the build sandbox: tools/devpatch/fullbake/run.sh <probe|check|search> <views file>...
mode=$1; shift
rc=0
for v in "$@"; do
    tools/devpatch/cameras.sh $mode "$v" "/cache/pics2516/out/$(basename "$v" .cameras)" || rc=1
done
exit $rc
