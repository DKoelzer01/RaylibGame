---
id: terrain.elevation
title: The height map (PlanetField::elevation)
kind: subsystem
area: terrain
topics: [elevation, rivers, ponds, erosion]
sources: [src/engine/voxel.cpp:PlanetField::elevation, src/engine/voxel.h:PlanetField, src/engine/erosion.h:PlanetErosion, src/engine/rivers.h:RiverNetwork, "#2524", "#2039", "#641", "decisions.md 2026-12-25"]
paths: [src/engine/voxel.cpp, src/engine/erosion.cpp, src/engine/rivers.cpp]
confidence: code-verified
supersedes: [terrain.invariant-water-only-cuts]
verified: 2026-12-04 b86e3ffe Terrain
status: reviewed
---
**Going forward (user, 2026-12-25):** the baked ground replaces the run-time valley cut, banks, bowls and other landforms added here (today's code, described below). Build nothing new the old way: no landform added at run time.
Ruling: docs/notes/decisions.md "Terrain: every landform comes out of one bake, in several passes"; plan: `claude-media/notes/terrain/2026-12-25-bake-plan.md`.

`PlanetField::elevation(dir, footprint)` returns the ground height in metres above sea level for a unit direction.
`radius` is sea level. In order:

1. Sandbox worlds return 50 m.
2. The land: with the bake, the baked height (`PlanetErosion::heightAt`, fine grid near, coarse far) plus detail and
   the biome's shape (`biomeShape`). `elevationBase` is the noise-only part that the shader ports.
3. Rivers (bake-native network). Valleys only on option B faces and footprint < 512 m (weight
   `clamp(2 - footprint/256)`): up to 48 river pieces within 175 m (`RiverNetwork::forEachPieceNear`) cut their valley
   (`PlanetErosion::valleyCut`); the wall slope comes from the rock (`0.5 + 5.5*k*k` m/m from `Strata_Hardness`, a
   GUESS, #641). `RiverNetwork::carve` lowers the ground to the bed, weighted by `clamp(2 - footprint/16)` (gone by a
   32 m footprint). `RiverNetwork::freeboard`, same weight, then raises a low bank (below).
4. Ponds: a bowl within the pond's radius, faded by `clamp(2 - footprint/48)`; on option B also a bank out to
   `kPondBank` (30 m).

**Invariant: with the bake, water only cuts the ground.** Rivers, lakes and ponds lower the baked ground to their bed
or bowl; they never raise it into banks, levees or pedestals (#359; built-up banks read as canals, #264). The one
exception is `freeboard` (#2524): it closes gaps of up to 5 m where the ground lay under the river's level just past
the water's edge; never inside water, plunge pools or lakes (`RAYLIBGAME_RIVER_FREEBOARD=0` off). If broken: water
standing above the land beside it. `world/surface-consistency` gates the share of open river sides (perched water is
only a metric there). Do not fix "water in the air" by raising ground in a new place; fix the level or the cut.

Related queries on `PlanetField`: `waterElevation` (returns `kNoWater` = -1e9 where dry), `riverBankHeight`,
`riverChannel(dir)` (1 inside the channel and 3 m beyond, 0 by 15 m; used for dry channels, #1438),
`waterSourceAt` (kind 0 none, 1 river, 2 lake, 3 pond).

Two thread-local switches change what `elevation` returns: `tIgnoreBake` (noise terrain only; the GPU point test uses
it) and `tBakeInput` (the ground the bake starts from). Reset them after use.

Cost: `elevation` is the expensive call. Blocks call it once per grid node, not per sample
(`terrain.block-sampling`). Do not call it per voxel in new code; `perf/elevation-cost` watches it.
