#!/bin/sh
# Inside the build sandbox: tools/devpatch/basin_patch.sh <mountain|lowland> <outlet link> <out dir>
# The step 2 basin patches (<set>-a/-b.patch) from the river solver: floor +-100 m, rock cut 20 m, step 1 cut 20 m.
set -e
kind=$1; outlet=$2; O=$3; D=/cache/census
mkdir -p "$O/levels"
rl=$(dirname "$(find "$(dirname "$GAME")/.." /cache/out -name raymath.h 2>/dev/null | head -1)")
g++ -O2 -std=c++17 -I src/engine -I "$rl" tools/riversolve/solve.cpp src/engine/strata.cpp -o /tmp/solve
/tmp/solve $D/run42.log $D/nodes_42.csv 2571218620 "$O/levels" dump "$outlet" 100 20 20 || echo "solve: exit $?"
for v in a b; do
    PYTHONDONTWRITEBYTECODE=1 python3 tools/devpatch/make_patch.py $D/run42.log --census-dir "$O/levels" --kind "$kind" --outlet "$outlet" --variant $v --out "$O/$kind-$v.patch"
done
