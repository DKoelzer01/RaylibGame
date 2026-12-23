#!/bin/sh
# Inside the build sandbox (no GPU needed; world/devriver-views with no pictures).
#   cameras.sh search <views> <out dir> <label=patch|->...   every variant's candidates, then the cameras passing in all
#   cameras.sh check  <views> <out dir> <label=patch|->...   the check by numbers on the views file, per variant
# <views> may hold 'link' records (a basin patch does): a view may then move to another point of the reach.
set -u
mode=$1; views=$2; O=$3; shift 3
mkdir -p saves "$O"
[ -f saves/bench.sav.erosion ] || cp /cache/step0/bake.erosion saves/bench.sav.erosion 2>/dev/null || true
rc=0; files=""
for a in "$@"; do
    label=${a%%=*}; patch=${a#*=}
    echo "== $mode $label"
    ( [ "$patch" != - ] && export RAYLIBGAME_RIVER_DEVPATCH="$patch"
      export RAYLIBGAME_DEVPATCH_VIEWS="$views" RAYLIBGAME_DEVPATCH_PICK=0 RAYLIBGAME_SLIDE_SHOTS="$O"
      if [ "$mode" = search ]; then export RAYLIBGAME_DEVPATCH_SEARCH="$O/search-$label.txt"; else export RAYLIBGAME_DEVPATCH_CHECK=1; fi
      "$GAME" --scenario world/devriver-views --scenario-no-record > "$O/$mode-$label.log" 2>&1 ) || { rc=1; echo "$label: exit non-zero"; }
    grep "^devriver: check\|^devriver: search\|^scenario: .*FAIL\|^scenario: .*PASS" "$O/$mode-$label.log" | cut -c1-220
    files="$files $O/search-$label.txt"
done
[ "$mode" = search ] && python3 tools/devpatch/pick_views.py $files | tee "$O/picked.views"
exit $rc
