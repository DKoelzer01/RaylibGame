---
id: water.gotcha-diagonal-corner-clip-open
title: "water/diagonal-corner flakes: the plot-cell clip is deliberately open while a straddling fluid cell is wet"
kind: gotcha
area: water
topics: [water, scenarios, meshing]
sources: ["src/engine/voxel.cpp:MeshChunkWater", "src/engine/waterfield.cpp:ChunkSampler::wetCellMiddle", "src/engine/world.cpp:MarkWaterDirty", "tests/scenarios/water_diagonal_corner.cpp", "#1773", "#2130", "#1696"]
paths: [src/engine/voxel.cpp, src/engine/waterfield.cpp, src/engine/world.cpp, tests/scenarios/water_diagonal_corner.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-17 d1cae81e lw23-kb-card-1696
status: draft
---
water/diagonal-corner intermittently fails "no water drawn past the diagonal corner" (pastVerts == 0 at each 0.5-s check from t = 3 s) at simWet 0: a transient, not a mesher bug. (1) The plot-cell clip in voxel.cpp MeshChunkWater (#1773) cuts triangles only when dryBeside holds, which requires !holdsWet (probing ChunkSampler::wetCellMiddle, src/engine/waterfield.cpp); the scenario's site frame is turned against the plot, so mid-slosh a straddling wet cell's middle can fall in the corner cell and the clip deliberately lets water in there. (2) Water redraw is wall-clock paced (world.cpp MarkWaterDirty: 0.1 s near, 0.2/0.5/1 s coarser), so a check samples a remesh built while sloshing after the live sim settled to 0. The density blend's diagonal cut (ChunkSampler::density's solidAt rule; WaterField.SurfaceStopsAtADiagonalCorner) is not the gap. Attribution is inference from code, not runtime-confirmed.
