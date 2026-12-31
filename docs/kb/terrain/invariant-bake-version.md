---
id: terrain.invariant-bake-version
title: A changed bake result needs a new kErosionBakeVersion
kind: invariant
area: terrain
topics: [erosion, cache, ci]
sources: [src/engine/erosion.h:kErosionBakeVersion, src/engine/erosion.cpp:ErosionParamsKey, tools/ci/static_checks.sh, tools/ci/protocol_reservations.txt, "#2009", src/engine/voxel.cpp:PlanetField::testBakeInputHeight]
paths: [src/engine/erosion.h, src/engine/erosion.cpp, tools/ci/protocol_reservations.txt, src/engine/voxel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-review-3893
status: reviewed
---
`kErosionBakeVersion` (`src/engine/erosion.h`, with its history comment) is mixed into `ErosionParamsKey`, so a bump
makes every cached bake rebuild.

Rule: any change that alters the grids the bake produces (erosion maths, its input ground, strata or biome inputs)
bumps the version and notes it in the history comment.

Reserve the number first in `tools/ci/protocol_reservations.txt`, which lists the taken ones:
`erosion <n> | <branch> | <issue> | <what>`. `tools/ci/static_checks.sh` fails a version that differs from the base
without such a line; `reservation_clash.sh` fails a number reserved for another issue (#2009). A missing bump only
draws a warning, and only for `erosion*.cpp/h`: bake inputs in `voxel.cpp`, `strata.cpp` or `canyons.cpp` draw none.

If broken: old caches load as valid and show the old world; host and client hold different bakes under one key.

Of two open PRs that bump, the second to merge takes staging in and keeps its own number, both reservation lines
and the history comment. A bump costs every runner scenario one cold bake (`terrain.gotcha-stale-bake-cache`).

An A/B env switch that changes what the bake computes mixes a marker into `ErosionParamsKey` when switched off
(`const int m = 0x<issue>; mix(&m, sizeof m);`) instead of bumping; without it both runs load one cache and show no
difference. A switch that only reads the bake needs none.

A term added only to `PlanetField::densityNear` (and `terrain.glsl`) is not a bake input: the bake reads `land().h`
under `tBakeInput`, so it needs no bump. It can still move the density golden (`terrain.test-map-gpu-check`).
