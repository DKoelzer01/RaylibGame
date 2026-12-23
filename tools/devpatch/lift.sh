#!/bin/sh
# Inside the build sandbox: tools/devpatch/lift.sh <today|keep|coast|cap30>
label=$1; O=/cache/step2lift/$label
mkdir -p $O; rm -rf saves; mkdir -p saves
[ $label != today ] && export RAYLIBGAME_RIVER_FLOOR=1
case $label in coast) export RAYLIBGAME_RIVER_RAISE=coast;; cap*) export RAYLIBGAME_RIVER_RAISE=${label#cap};; esac
STEP2CENSUS_OUT=$O "$GAME" --scenario world/step2-jump-census --scenario-no-record > $O/run.log 2>&1
rc=$?
grep -E '^jump: (R|point)|^river-floor|^scenario: .*(FAIL|PASS)' $O/run.log | cut -c1-600
exit $rc
