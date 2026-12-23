#!/bin/sh
# Inside the build sandbox: the coast step 2 camera check at 60600, with the river level probe (#2516).
export RAYLIBGAME_RIVER_PIN="$(awk '/^view/ {printf "%s,%s;", $6, $7}' tools/devpatch/fullbake/lowland60600.cameras)"
LABELS=step2 tools/devpatch/cameras.sh check tools/devpatch/fullbake/lowland60600.cameras /cache/pics2516/out/coast60600
rc=$?
grep "^river-pin\|^devriver: check" /cache/pics2516/out/coast60600/check-step2.log
exit $rc
