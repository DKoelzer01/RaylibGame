#!/bin/sh
# Inside the build sandbox: tools/devpatch/shoot.sh <mountain|lowland>:<pick|today|step1|step2>...
# The patch files (make_patch.py) are read from /cache/step2/patch/<set>-{a,b}.patch; pictures go to
# /cache/step2/pics/<set>/<variant>/. pick fixes the cameras on the step 2, today's and step 1 ground in turn (no pictures
# kept); the other variants then use the same ones.
mkdir -p saves /cache/step2
P=/cache/step2/patch
run() {
    [ -f saves/bench.sav.erosion ] || cp /cache/step2/bake.erosion saves/bench.sav.erosion 2>/dev/null \
        || cp /cache/step0/bake.erosion saves/bench.sav.erosion 2>/dev/null
    "$GAME" --scenario world/devriver-views --scenario-no-record 2>&1 | grep -v "^bench:" | grep -i "devriver\|PASS\|FAIL\|error\|phases"
}
# shot <out> <views> <pick: 2 choose, 0 use> <patch or -> <caption>
shot() {
    mkdir -p "$1"
    echo "== $1"
    ( [ "$4" != - ] && export RAYLIBGAME_RIVER_SOLVE="$4"
      export RAYLIBGAME_DEVPATCH_VIEWS="$2" RAYLIBGAME_DEVPATCH_PICK="$3" RAYLIBGAME_SLIDE_SHOTS="$1" RAYLIBGAME_DEVPATCH_CAPTION="$5"
      run )
}
for arg in "$@"; do
    s=${arg%%:*}; v=${arg#*:}; O=/cache/step2/pics/$s
    W="seed 42 $s basin"
    C="dev patch, old fall sheet, rock beds invented (probability 0.4)"
    case $v in
    pick) shot $O/pick $P/$s-b.patch 2 $P/$s-b.patch -; cp $O/pick/views.txt $O/v1.txt
          shot $O/pick $O/v1.txt 2 - -; cp $O/pick/views.txt $O/v2.txt
          shot $O/pick $O/v2.txt 2 $P/$s-a.patch -; cp $O/pick/views.txt $O/$s.views ;;
    today) shot $O/today $O/$s.views 0 - "$W: today's game" ;;
    step1) shot $O/step1 $O/$s.views 0 $P/$s-a.patch "$W: step 1, today's ground, rock cut 20 m; $C" ;;
    step2) shot $O/step2 $O/$s.views 0 $P/$s-b.patch "$W: step 2, ground moved (floor 100 m + cut 20 m); $C" ;;
    esac
done
