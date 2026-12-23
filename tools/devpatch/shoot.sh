#!/bin/sh
# Inside the build sandbox: tools/devpatch/shoot.sh <set>[:<variant>]...   sets: hash demo cliff rich lowland mountain
# Pictures in /cache/step0/<set>/<variant>/ (with views.txt, the cameras the pick chose, shared by the variants).
mkdir -p saves /cache/step0
[ -f /cache/step0/bake.erosion ] || cp /cache/falls-shots/bake.erosion /cache/step0/bake.erosion
P=tools/devpatch/seed42
run() { cp /cache/step0/bake.erosion saves/bench.sav.erosion; "$GAME" --scenario "$1" --scenario-no-record 2>&1 | grep -v "^bench:" | grep -i "devriver\|FAIL\|error\|rivers:"; }
# shot <out> <views> <pick 0|1> <patch or -> <caption> [subbeds]
shot() {
    mkdir -p "$1"
    echo "== $1 ($5)"
    ( [ "$4" != - ] && export RAYLIBGAME_RIVER_DEVPATCH="$4"
      [ -n "$6" ] && export RAYLIBGAME_DEV_SUBBEDS="$6"
      export RAYLIBGAME_DEVPATCH_VIEWS="$2" RAYLIBGAME_DEVPATCH_PICK="$3" RAYLIBGAME_SLIDE_SHOTS="$1" RAYLIBGAME_DEVPATCH_CAPTION="$5"
      run world/devriver-views )
}
# set <name> <patch a> <patch b> [b without coast]
basin() {
    O=/cache/step0/$1
    case $V in ""|step12)
    [ -f $O/pick/views.txt ] || shot $O/pick $3 2 - "cameras on today's ground"
    shot $O/step12 $O/pick/views.txt 1 $3 "seed 42 $1 basin, steps 1+2, unlimited lowering (column A: counterfactual, fall > 5 m over 50 m, half from rock)" ;; esac
    case $V in ""|today)
    shot $O/today $O/step12/views.txt 0 - "seed 42 $1 basin, today (no census column)" ;; esac
    case $V in ""|step1)
    shot $O/step1 $O/step12/views.txt 0 $2 "seed 42 $1 basin, step 1 (column A: counterfactual, fall > 5 m over 50 m, half from rock)" ;; esac
    case $V in ""|nocoast)
    [ -n "$4" ] && shot $O/step12-nocoast $O/step12/views.txt 0 $4 "seed 42 $1 basin, steps 1+2 without coast change (column A: counterfactual)" ;; esac
}
for s in "$@"; do
    V=""
    case $s in *:*) V=${s#*:}; s=${s%%:*} ;; esac
    case $s in
    hash) echo "== switch off"; run world/devriver-ground ;;
    demo) shot /cache/step0/demo/pick $P/demo.patch 2 - "cameras on today's ground"
          shot /cache/step0/demo/on /cache/step0/demo/pick/views.txt 1 $P/demo.patch "hand-made fall (demo, no census column)"
          shot /cache/step0/demo/today /cache/step0/demo/on/views.txt 0 - "today (no census column)" ;;
    cliff) [ "$V" = subbeds ] || shot /cache/step0/cliff/today tools/devpatch/cliff.views 1 - "today: one face per bed"
           [ "$V" = today ] || shot /cache/step0/cliff/subbeds /cache/step0/cliff/today/views.txt 0 - "sub-beds, median 8 m (invented values)" 8 ;;
    rich) basin cause-rich $P/rich-a.patch $P/rich-b.patch ;;
    mountain) basin median-mountain-no-caused-fall $P/mountain-a.patch $P/mountain-b.patch ;;
    lowland) basin median-lowland-no-caused-fall $P/lowland-a.patch $P/lowland-b.patch $P/lowland-b1.patch ;;
    esac
done
