---
id: terrain.cave-graph
title: The cave graph
kind: subsystem
area: terrain
topics: [caves, underground, density, gpu]
sources: [src/engine/voxel.cpp:CaveCell, src/engine/voxel.cpp:CaveGraphDistance, src/engine/voxel.h:PlanetField, src/engine/cavekinds.h, src/engine/underground.cpp, "docs/notes/architecture.md#Caves", "#615", "#1022", "#1465", "#2070", "#1076", "#1357", src/engine/voxel.cpp:GatherCaveSegs]
paths: [src/engine/voxel.cpp, src/engine/voxel.h, src/engine/cavekinds.h, resources/compute/terrain.glsl, resources/compute/terrain_density.comp]
confidence: code-verified
supersedes: [terrain.gotcha-cave-segment-cap]
verified: 2026-12-04 b86e3ffe Terrain
status: reviewed
---
Caves are a graph of segments, not noise (on by default since #1022; `RAYLIBGAME_CAVES=0` is the old noise caves).

**Cells.** Space is cut into cells of 256 m (`kCaveCell`). `CaveCell(f, seed, cx, cy, cz, band)` builds one cell's
content once, from `std::mt19937` seeded by a hash of (seed, cell, band), and caches it (32 locked shards). A cell
holds `CaveSeg{a, b, up, ra, rb, flat, kind, ...}` segments plus mouths, crystal caves, links and ice forms. A point
gathers segments from cells within `kCaveCellReach` = 3.

**Depth bands** (#2070): 3 bands (`kCaveBands`); band networks sit around 0, 375 and 700 m under sea level
(`kCaveBandSphere`) with 200 m reach. Band 0 keeps the pre-band values so its caves did not move. Connectors
(`CaveLink`, slope at most `kLinkSlope` 0.577, radius at least `kLinkMinR` 2.5 m) join the bands down to the mantle.
The depth names used by gameplay (shallow 25-250 m, middle 250-500 m, deep 500 m and below) are the user's ruling,
held in the depth table (`src/engine/underground.cpp`, unit test `DepthTable.BandsAndTheirOrder`).

**Kinds**: passage, mouth, solid, chamber, cavern, sheet, geode, fissure, alcove (`terrain.cave-kinds`). Shares such as
`kCavernShare` 0.006, `kSheetShare` 0.03, `kFissureShare` 0.6 are GUESSes.

**Carving.** `PlanetField::caveDistance(...)` returns the distance to the nearest cave wall; `densityNear` carves
where it is under `2 * max(footprint, 1) + 2` and then adds rubble (`solid`). The shader twin is `caveGraphDistance`
in `terrain.glsl`. The GPU never repeats the random choices: per block the CPU sends the segments
(`blockCaveSegs`, 6 vec4 each, at most `kGpuCaveSegsMax` = 256).

**Trap: over 256 segments a block leaves the GPU path.** `blockCaveSegs` then fails and `RequestNode` builds the whole
chunk on the CPU, 10-30x slower per block with any segment (the -O3 `caves/block-cost` table on #2070,
2026-11-28; the largest count seen then was 30 segments). A feature that adds segments, or a kind with a large
reach (chambers are listed by blocks hundreds of metres away), raises the per-block cost and the share of blocks over
the cap; nothing fails, streaming just gets slower (#1060, #2199). Measure with `caves/block-cost` and
`caves/chunk-build` before and after. Do not raise the cap without checking the shader's loop cost.

**Queries for gameplay**: `nearestCaveMouth` (kind -1 any, 0 hillside, 1 karst sink, 2 resurgence, 3 chamber centre), `caveMouthsList`, `faultFissuresNear`, `caveLinksNear`, `shaftsNear`, `caveSpansNear`, `caveEntrancesNear`, `wetPassagesNear` (#1357: the water-carrying passages near a point, nearest first, for the cave stream emitters). Cave segments carry NO per-segment wet or river flag — nothing in generation marks a karst river passage (#1052) or a wet column — so `wetPassagesNear` derives wetness read-only: a kind 1 (karst sink) or kind 2 (resurgence) entrance within 60 m of the passage's axis point, else `caveWetColumn(dir, elevation(dir))` over 0.3 (#1226's rule, `src/space/animals.cpp`). It never changes generation.

**Tools**: `--cave-stats`, `--cave-islands` (need `--bench 1` to create the world). Tests:
`terrain.test-map-caves`. Switches: `terrain.switch-caves`.

Rules: `terrain.invariant-cave-rng-order`. Floating rock is fixed at the source (the carve), never by a
connected-component pass (`terrain.deadend-floating-rock`). Structures (mineshafts, dungeons) are box
carves saved as terrain edits; they do not touch the density function (#1468).

**Adding a per-block emit in `GatherCaveSegs`** (`src/engine/voxel.cpp`): the geode block comes last and starts with
`if (!geodes || f.moon) return;`. Code placed after that line is silently skipped with `RAYLIBGAME_GEODES=0` or on a
moon. Put a new emit between the band loop and the geode block, as the alcove emit is (#2528).
