---
id: water.gotcha-diagonal-corner-clip-open
title: "water/diagonal-corner flakes: the plot-cell clip is deliberately open while a straddling fluid cell is wet"
kind: gotcha
area: water
topics: [water, scenarios, meshing]
sources: ["src/engine/voxel.cpp:MeshChunkWater", "src/engine/waterfield.cpp:ChunkSampler::wetCellMiddle", "src/engine/world.cpp:UpdateWater", "tests/scenarios/water_diagonal_corner.cpp", "#1773", "#2130"]
paths: [src/engine/voxel.cpp, src/engine/waterfield.cpp, src/engine/world.cpp, tests/scenarios/water_diagonal_corner.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kbw-factcheck
status: draft
---
`water/diagonal-corner` check "no water drawn past the diagonal corner" can see water there while the pen sloshes, with
no simulated water outside it. (1) The plot-cell clip in `MeshChunkWater` (#1773) cuts only where `dryBeside` holds: an
open cell beside a block with no wet fluid cell's middle (`ChunkSampler::wetCellMiddle`) in it, its four sides or the cell
under it. The scenario's fluid cells are turned against the plot, so mid-slosh a straddling wet cell's middle can lie in
the corner cell. (2) Water redraws are paced by wall clock (`world.cpp:UpdateWater`: at least 0.1 to 1 s by level and
distance).

So the scenario counts past-corner triangles only after its settle gate (`S.quiet >= 3`), and sets `needsRender` (#2130).
