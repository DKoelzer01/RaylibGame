---
id: water.water-mesh
title: How water is drawn: snapshots, the chunk water mesher, redraw pacing
kind: subsystem
area: water
topics: [rendering, mesher, snapshots]
sources: [src/engine/waterfield.h:WaterField::ChunkSampler, src/engine/waterfield.cpp:Publish, src/engine/waterfield.cpp:ChunkSampler::openSurface, src/engine/waterfield.cpp:kShallow, src/engine/waterfield.cpp:kFilmLift, src/engine/voxel.cpp:MeshChunkWater, src/engine/voxel.cpp:BuildChunkWater, src/engine/voxel.cpp:BuildChunkMeshFromBase, src/engine/world.cpp:UpdateWater, src/engine/world.cpp:MarkWaterDirty, src/engine/world.cpp:RequestWater, src/engine/object.cpp:Chunk::uploadWater, src/engine/fluid.cpp:Fluid::BindKindUniforms, src/engine/fluid.cpp:kFilmHoldSteps, "#360", "#366", "#381", "#649", "#660", "#677", "#2759", "#2760", "docs/notes/testing.md"]
paths: [src/engine/waterfield.h, src/engine/waterfield.cpp, src/engine/voxel.cpp, src/engine/world.cpp, src/engine/object.cpp, src/engine/fluid.cpp, resources/water.fs]
confidence: code-verified
supersedes: []
verified: 2026-12-04 fa7f157d water-session
status: reviewed
---
**Path.** Step job -> `WaterField::Publish(snapshot, dirty boxes)` -> main thread `UpdateWater` (world.cpp) takes the
boxes (`WaterField::TakeDirty`) and marks the nodes at every level of detail whose samples reach a box
(`MarkWaterDirty`). For a dirty node in the draw list it submits one of two jobs:
- the node has a `ChunkWaterCache` (terrain density, height grid; kept by the last full build): `RequestWater` -> job tagged `JobTag::WaterRebuild` -> `BuildChunkWater` -> `MeshChunkWater` (voxel.cpp);
- no cache: a full node build (`RequestNode`; `BuildChunkMeshFromBase` calls `MeshChunkWater` and keeps a cache), and
  only if a probe `ChunkSampler` finds published bricks in the node.

The main thread uploads the result (`Chunk::uploadWater`) unless the chunk's terrain cache changed meanwhile or the
result's `waterSeq` is older than the chunk's. Mesher: `water.mesh-chunk-water`. Shader (`resources/water.fs`;
`Fluid::BindKindUniforms` sets `fluidColors`, `fluidGlows`, `fluidDebug`): `water.water-shader`.

**One surface, one mesh.** The mesher marches a water density (`water.water-density-iso`). Where a published brick
covers a point, `ChunkSampler::density(p, kind, wd)` answers from the snapshot; where none does it returns false and
the generated water decides (`WaterSurface::Reader::drawLevel` for inland levels, else the sea radius). A chunk has ONE
water mesh: up to 8 kinds are marched into the same buffers; a vertex carries its kind in its second texcoord.

**What is drawn is not what is simulated.** Fill units: 255 = one full cell.
- `WaterField::Brick::drawn` eases toward `fill` (#366): rising 40% of the gap a tick (25 ms), draining 1/8 a tick. The
  mesher reads `drawn`; queries, buckets and pumps read `fill` (exact volume).
- Fills under `kShallow` = 64 units (waterfield.cpp; 6.3 cm at 0.25 m cells) that do NOT rest on ground (a thin layer over
  water) are drawn only as part of a sheet (`ChunkSampler::openSurface`): a side neighbour of the same kind
  with 64+ units or a surface within 8 units, or a full fluid cell below.
- A film resting on ground (`FilmOnGround`, #2760) is one rule per cell, awake or asleep (#3420, user 2026-12-09): from
  `WaterField::FilmMinFill()` = 5 units (0.5 cm, was 1 cm until 2026-12-09 23:15) up it is drawn at least `kFilmLift` over its ground share (#649):
  `min(128, round(13 / CellSize))` = 52 units, about 5 cm; thinner is not drawn. Unit tests
  `WaterField.MovingFilmLiftOnlyOnGround`, `WaterField.FilmRuleIsPerCell`.
- **Draped films (#3420).** After marching, `MeshChunkWater` moves every vertex over film columns
  (`ChunkSampler::filmDepth`: the four-column blend of the films' real depths, 0 for dry columns; false near deep water or a
  layer on water) onto the chunk's own terrain: the iso of the terrain density `dens` found by bisection along the grid axis
  nearest the radial (within `kFilmReach` 45 cm), plus the film's depth, at least `kFilmVisMin` 1.5 cm (GUESS) and fading with
  the depth under 0.5 cm, so the edge tapers into the ground. A dry or undrawn-thin cell on the ground takes its wettest side
  neighbour's depth, as `surface()` does for the density. Their normal is the terrain's, and their triangles skip the 2 cm
  skin cull and the centre-under-land drop (the per-vertex shore cut still trims them; a lift of 4 cm showed plate edges, 1.5
  cm does not). `kFilmLift` still lifts the density the marching sees, so the draped
  vertices come from the same triangles as before. `RAYLIBGAME_FILM_DRAPE=0` draws the old stepped-bed film. Check:
  `fluid/film-view-axis` (vertex gap to the drawn terrain, share of triangles tilted over 45 degrees). Not done: the 150 m fade,
  LOD 1+ films (#2759).
- A brick counts as moving for `kFilmHoldSteps` = 300 steps (5 s at 60 steps a second, fluid.cpp) after it was last
  awake or easing (#660). That flag now only decides the drawn current (voxel.cpp), not whether a film is drawn.
- The mesher's skin cull: `water.mesh-chunk-water`.

**Pacing (wall clock).** `UpdateWater` uses `GetTime()`. A frame starts at most 64 water jobs, with at most half the
workers busy on them. Only nodes in the draw list redraw. A node waits since its last build the larger of: by level
0.1 s (level 0), 0.2 s (1-2), 0.5 s (3-4), 1 s (above); by distance, metres / 100 clamped to 0.1-1 s. It also waits
until its summed change passes `kShowMag` = 0, 8, 13, 26, 51 units (levels 0-4+) or 3 s since it went dirty. A node
out of the draw list for 5 s loses its water cache (its next change costs a full build). The step publishes a cell
when its drawn value moved 6+ units (0.6 cm at 0.25 m cells) or its solidity or kind changed. On the wall clock, a
fast no-render run sees fewer remeshes per sim second (`water/diagonal-corner`, #1773).

**Open rendering bugs (unconfirmed hypotheses):** #2759 (hex grid of caps on shallow water at LOD 1+); #2760 (moving
films lifted on top of still water). `kShallow`, the 8-unit sheet tolerance, the 6-unit publish threshold and
`kShowMag` are fill units and do not scale with the cell size; `kFilmLift` does.

Rendering-only changes need no CPU/GPU parity work and no save change, but need a capture (the `capture` skill).
Do not: add per-brick or per-kind meshes; read `drawn` for gameplay; lock while meshing (`water.water-mesher-threads`).
