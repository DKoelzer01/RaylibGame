#!/bin/sh
# Inside the build sandbox: tools/devpatch/jump.sh <today|step2>
label=$1; O=/cache/step2census/$label
mkdir -p $O; rm -rf saves; mkdir -p saves
cp /cache/pics2516/$label/bench.sav.* saves/ 2>/dev/null
[ $label = step2 ] && export RAYLIBGAME_RIVER_FLOOR=1
STEP2CENSUS_OUT=$O "$GAME" --scenario world/step2-jump-census --scenario-no-record > $O/run.log 2>&1
rc=$?
grep -E '^jump|^river-floor|falls:|MISS|HIT|^scenario: .*(FAIL|PASS)' $O/run.log | cut -c1-300
exit $rc
