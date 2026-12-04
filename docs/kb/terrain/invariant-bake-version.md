---
id: terrain.invariant-bake-version
title: A changed bake result needs a new kErosionBakeVersion
kind: invariant
area: terrain
topics: [erosion, cache, ci]
sources: [src/engine/erosion.h:kErosionBakeVersion, src/engine/erosion.cpp:ErosionParamsKey, tools/ci/static_checks.sh, tools/ci/protocol_reservations.txt, "#2009"]
paths: [src/engine/erosion.h, src/engine/erosion.cpp, tools/ci/protocol_reservations.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b5be3c6c terrain-verify
status: draft
---
`kErosionBakeVersion` (`src/engine/erosion.h`) is 37 on staging. It is mixed into `ErosionParamsKey`, so a bump makes
every cached bake rebuild.

Rule: any change that alters the grids the bake produces (erosion maths, its input ground, strata or biome inputs)
bumps the version and notes it in the history comment.

Before bumping, reserve the number in `tools/ci/protocol_reservations.txt` as
`erosion <n> | <branch> | <issue> | <what>` (31-37 are taken; the next free is 38). `tools/ci/static_checks.sh`
warns when `erosion*.cpp/h` code changed without a version change; that it rejects an unreserved erosion number is
unverified (#2009 tracks clashes the reservation check misses).

If broken: players' and CI's old caches load as valid and show the old world; host and client can hold different
bakes under one key.


A bump costs every runner scenario a cold bake once (`terrain.gotcha-stale-bake-cache`). A pure A/B switch should mix
a marker into the key instead of bumping.
