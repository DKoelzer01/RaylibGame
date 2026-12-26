#!/bin/sh
# (#2516) The grid pattern measured: each variant on 3 seeds, 4 runs side by side. Usage: measure.sh <stacksim> <out> name=args ...
sim=$1; out=$2; shift 2
mkdir -p "$out"
for v in "$@"; do
    name=${v%%=*}; args=${v#*=}
    for seed in 42 7 1234; do echo "$sim --list thin --threads 6 --no-order --fresh --seed $seed --out $out/$name-$seed --ruler $name $args > $out/$name-$seed.log"; done
done | xargs -d '\n' -P 4 -I{} sh -c '{}'
for v in "$@"; do name=${v%%=*}; cat "$out/$name"-*.log | grep -E "^ruler|^total"; done
