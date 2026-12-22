---
id: terrain.contract-terrain-edit-box
title: TerrainDeltasBuilder box edits: sd in metres, 1 m shell, fill paints only made points
kind: contract
area: terrain
topics: [terrain-edit, voxels, sdf]
sources: [src/engine/terraindeltas.cpp:TerrainDeltasBuilder::apply, "#693"]
paths: [src/engine/terraindeltas.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 59939ba6 kb-cards-water-terrain-3893b
status: draft
---
`TerrainDeltasBuilder::apply` (terraindeltas.cpp) with `e.box`: `shapeDist` is the oriented box SDF in METRES (axes
`e.ax/ay/az`, half extents `e.half`); points with `sd >= 1.0f` are skipped - a 1 m shell outside the box is still
processed. Constants in the same file: `kVoxelSize` (0.25 m lattice), `kDeltaStep` (1/64, about 6 cm), `ISO_LEVEL`
(0.5), `DENSITY_GRADIENT` (about 0.256 per m).

FILL: `fillTo = ISO_LEVEL - DENSITY_GRADIENT * sd`; air points below `fillTo` are raised to solid. `e.paint >= 0`
colours ONLY made points (was air, raised to at least ISO_LEVEL): fill over already-solid ground keeps its material,
so a painted cap must stand above the natural surface.

CARVE: `carveTo = ISO_LEVEL + DENSITY_GRADIENT * sd - 0.125 * kDeltaStep` (#693: 8 mm below the face); density above
`carveTo` is dug. `setMat(i, 0)` - the point loses placed material - only when `sd < 0.0f` strictly, so a lattice
point exactly at the carve face can be dug to air yet keep its paint.
