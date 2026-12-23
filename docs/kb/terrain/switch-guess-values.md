---
id: terrain.switch-guess-values
title: Provisional (GUESS) values in terrain
kind: switch
area: terrain
topics: [guess, tuning]
sources: [src/engine/voxel.cpp, src/engine/world.cpp, src/engine/voxel.cpp:PlanetField::elevation, "decisions.md 2026-11-27", "#641", "#1964", "#2431", "#2479", tests/scenarios/caves_islands.cpp:kPerChamber]
paths: [src/engine/voxel.cpp, src/engine/world.cpp, src/engine/erosion.h, tests/scenarios/caves_islands.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Terrain
status: reviewed
---
Values marked GUESS in code or rulings await the user's confirmation; a spec tunes one only as its stated purpose and
reports it on the decisions issue #2479.

- Cave shares: `kCavernShare` 0.006, `kSheetShare` 0.03, `kFissureShare` 0.6 (`src/engine/voxel.cpp`).
- River valley wall slope 0.5 to 6 m/m by rock hardness (`PlanetField::elevation`, #641).
- Option B's values: 100 m bake, dt 4, valleys 15-60 m deep, half-width 40 m plus 4x for rivers, breach up to 8 m
  (decisions.md 2026-11-27, #1964).
- `kMergeSlack` 1.2 (LOD merge hysteresis), `kMaxLodZoom` 16 (telescope), the 2.0 ms GPU density budget
  (`src/engine/world.cpp`).
- Scenario budgets: floating rock per chamber 17 m^3, per cavern 590 m^3, per sheet cave 13.8 m^3 (`caves/islands`);
  `perf/teleport-refine` worst 2.0 s; the river-side and plunge-pool shares in `world/surface-consistency`.

Not GUESSes (rulings): hillslope 15; depth bands 25-250 / 250-500 / 500+ m; terrain detail factors 2 / 2.5 / 3 / 4.
