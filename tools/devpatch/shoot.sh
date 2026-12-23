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
# basin <set> <outlet> <label>: cameras are fixed in tools/devpatch/seed42/<set>.views (made by <set>:pick, no pictures:
# picked on the steps 1+2 ground, then re-checked on today's and step 1's).
basin() {
    O=/cache/step0/$1
    W="seed 42 $3 $2"
    C="census column B on today's levels, share 0.3, invented beds"
    case $V in
    pick) shot $O/pick $P/$1-b.patch 2 $P/$1-b.patch -; cp $O/pick/views.txt $O/v1.txt
          shot $O/pick $O/v1.txt 2 - -; cp $O/pick/views.txt $O/v2.txt
          shot $O/pick $O/v2.txt 2 $P/$1-a.patch -; cp $O/pick/views.txt $O/$1.views ;;
    today) shot $O/today $P/$1.views 0 - "$W: today's game (no census column)" ;;
    step1) shot $O/step1 $P/$1.views 0 $P/$1-a.patch "$W: step 1, limit 6 m; $C" ;;
    step12) shot $O/step12 $P/$1.views 0 $P/$1-b.patch "$W: steps 1+2, limit 12 m, no runtime valley cut; $C" ;;
    esac
}
# look:<demo|rich|mountain>: the step 1 look, then the same cameras on the step 0 shapes and on today's ground.
look() {
    O=/cache/step1look/$1
    case $1 in demo) N=demo; L=demo-look ;; *) N=$1-a; L=$1-a-look ;; esac
    ( export RAYLIBGAME_STEP1_LOOK=1; shot $O/look $P/$L.patch 1 $P/$L.patch "$1: step 1 look prototype (invented shapes)" )
    shot $O/step0 $O/look/views.txt 0 $P/$N.patch "$1: step 0 shapes"
    shot $O/today $O/look/views.txt 0 - "$1: today's game"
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
    rich) basin rich 22360 "basin chosen for its falls" ;;
    mountain) basin mountain 228483 "median mountain basin" ;;
    lowland) basin lowland 192952 "median lowland basin" ;;
    look) look ${V:-demo} ;;
    esac
done
