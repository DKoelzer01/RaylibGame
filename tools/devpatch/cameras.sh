#!/bin/sh
# Inside the build sandbox (no GPU needed; world/devriver-views with no pictures), today's game vs the step 2 full bake.
#   cameras.sh probe  <views> <out dir>   falls and centreline round every subject, per variant
#   cameras.sh check  <views> <out dir>   the check by numbers on the views file, per variant
#   cameras.sh search <views> <out dir>   every variant's candidates, then the cameras passing in both
# LABELS=today or LABELS=step2 runs one variant (a fresh bake of each does not fit one sandbox call's 900 s).
# Each variant's bake is kept in /cache/pics2516 (the first run of a variant bakes it).
set -u
mode=$1; views=$2; O=$3
mkdir -p "$O" /cache/pics2516
rc=0; files=""
for label in ${LABELS:-today step2}; do
    echo "== $mode $label $views"
    rm -rf saves; mkdir -p saves
    cp /cache/pics2516/$label/bench.sav.* saves/ 2>/dev/null || true
    ( if [ $label = step2 ]; then export RAYLIBGAME_RIVER_FLOOR=1; fi
      export RAYLIBGAME_DEVPATCH_VIEWS="$views" RAYLIBGAME_DEVPATCH_PICK=0 RAYLIBGAME_SLIDE_SHOTS="$O"
      case $mode in
        search) export RAYLIBGAME_DEVPATCH_SEARCH="$O/search-$label.txt" ;;
        probe) export RAYLIBGAME_DEVPATCH_FALLS=1 ;;
        *) export RAYLIBGAME_DEVPATCH_CHECK=1 ;;
      esac
      "$GAME" --scenario world/devriver-views --scenario-no-record > "$O/$mode-$label.log" 2>&1 ) || { rc=1; echo "$label: exit non-zero"; }
    mkdir -p /cache/pics2516/$label && cp saves/bench.sav.* /cache/pics2516/$label/ 2>/dev/null
    grep "^devriver: \(check\|search\|probe\)\|^river-floor\|^river-pin\|^scenario: .*FAIL\|^scenario: .*PASS" "$O/$mode-$label.log" | cut -c1-240
    files="$files $O/search-$label.txt"
done
[ "$mode" = search ] && python3 tools/devpatch/pick_views.py $files | tee "$O/picked.views"
exit $rc
