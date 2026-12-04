---
id: terrain.gotcha-bake-change-moves-tests
title: A bake change moves what other tests sample
kind: gotcha
area: terrain
areas: [terrain, water]
topics: [erosion, bake, testing, caves, ponds]
sources: ["#2025", "#2158", "#2104", "#2858", tests/scenarios/world_ponds.cpp, tests/scenarios/caves_islands.cpp, C:/Users/dewey/RaylibGame-terrain/build/session-handoff.md]
paths: [src/engine/erosion.cpp, src/engine/strata.cpp, tests/scenarios/caves_islands.cpp, tests/scenarios/world_ponds.cpp]
confidence: session-claim
supersedes: []
verified: 2026-12-04 b86e3ffe Terrain
status: reviewed
---
Symptom: after a bake version bump a test far from the change fails or shifts: floating rock in caves, pond
counts, a view scenario with no site to show.

Cause: the bake moves the ground and everything placed from it. Seen (Terrain session's handoff, 2026-11-28, not
re-measured):
- `caves/islands`: the chambers' floating rock jumped with a bake change; a run at the commit before it cleared
  the cave code (#2104, #2025);
- bake 36 (skewed beds): seed 42's ponds 1,174 -> 769; `world/ponds` (floor 290) still passed (#2158);
- bake 37: swamp ground about 2 m higher (#2858).

What to do: compare the bake version of the two runs before blaming a cave or water change. With a bake change,
report the pond count, the fall count and the `caves/islands` sample before and after; tell Water when levels or
ponds move (`terrain.contract-water`); update the goldens in the same PR (`terrain.test-map-gpu-check`).
