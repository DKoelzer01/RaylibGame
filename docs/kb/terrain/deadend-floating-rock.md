---
id: terrain.deadend-floating-rock
title: "Floating rock in caves: three approaches ruled out"
kind: deadend
area: terrain
topics: [caves, floating-rock, determinism]
sources: ["#2025", "#215", "#2431", "PR #2512", "PR #2539", C:/Users/dewey/RaylibGame-terrain/build/session-handoff.md, src/engine/cavekinds.h:kCaveKinds]
paths: [src/engine/voxel.cpp, src/engine/cavekinds.h]
confidence: session-claim
supersedes: [terrain.deadend-floating-rock-component-pass, terrain.deadend-cave-squeeze-and-seam-fade]
verified: 2026-12-04 b86e3ffe Terrain
status: reviewed
---
Ruled out by the Terrain session (2026-11-28 to 12-01; numbers checked against its handoff in review, not
re-measured):

1. A connected-component pass over generated density. Density is computed per sample, per chunk, on CPU and GPU,
   with no stored field: a pass would depend on chunk load order, break at seams, need a second GPU pass and differ
   between host and client. Component labelling is only for rock the player cuts loose (#215).
2. Lowering the squeeze term 0.1 -> 0.05 -> 0.03: floating rock went up, 472 -> 533 -> 633 m^3.
3. Fading the seam where a passage enters a chamber: 302 -> 296 m^3 only (another sample).

What helped (merged): the chamber's `wander` (PR #2512) and `crease` 0.5 (PR #2539) in
`src/engine/cavekinds.h:kCaveKinds`, and a smooth-min merge between bores (`terrain.switch-caves`,
`RAYLIBGAME_CAVE_MINWALL`, #2025). #2431 also planned a roof rule (sizes GUESS).

Measure with `caves/islands` per room: a bake change moves chambers into the sample (#2025).
