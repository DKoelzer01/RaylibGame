#!/bin/bash
# STUDY ONLY. In the sandbox, cwd = the repo: builds s0firstwin at -O3 into /tmp and runs `live`, the rivers side by side.
set -e
O=/tmp/s0fw; mkdir -p $O; E=src/engine
for f in tests/bench/s0firstwin/main.cpp $E/{s0sites,s0profile,swe,swe3d,swe_tier,swe_carry,swe_columns,swe_capfallback,jobsystem,s0save}.cpp; do
  ccache g++ -std=c++17 -O3 -DNDEBUG -ffp-contract=off -I$E -Isrc -c $f -o $O/$(basename $f .cpp).o & p="$p $!"
done
for i in $p; do wait $i; done
g++ -o $O/h $O/*.o -pthread
for r in small spot large; do timeout 780 $O/h live $r 1 > $O/$r.log 2>&1 || echo "$r rc $?" >> $O/$r.log & done
wait
for r in small spot large; do grep -v '^S0T sim' $O/$r.log; echo "-- $r time map (sim s: wall ms), full settle"; awk '/^== /{n++} n==1' $O/$r.log | grep '^S0T sim' | awk 'NR%3==0' ; done
