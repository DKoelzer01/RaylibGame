---
id: water.mesh-chunk-water
title: "Inside MeshChunkWater: density, marching, shore clip, culls, vertex data"
kind: subsystem
area: water
topics: [rendering, mesher, lod]
sources: [src/engine/voxel.cpp:MeshChunkWater, src/engine/voxel.cpp:GeneratedWaterOf, src/engine/voxel.cpp:BuildChunkWater, src/engine/voxel.cpp:kSkin, src/engine/voxel.cpp:kWaterCoarse, src/engine/voxel.cpp:kFlowSurface, src/engine/voxel.h:ChunkWaterCache, src/engine/voxel.h:ChunkMeshData, src/engine/waterfield.cpp:ChunkSampler::density, src/engine/waterfield.cpp:ChunkSampler::surface, src/engine/waterfield.cpp:ChunkSampler::generatedColumn, src/engine/waterfield.cpp:ChunkSampler::ChunkSampler, src/engine/waterfield.cpp:ChunkSampler::simFlow, "#381", "#423", "#613", "#677", "#696", "#1091", "#1590", "#1773", "#2493", "#3417", "#3446"]
paths: [src/engine/voxel.cpp, src/engine/voxel.h, src/engine/waterfield.cpp, src/engine/waterfield.h, resources/water.vs]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 kbpilot-w3
status: reviewed
---
`MeshChunkWater(field, out, dens, grid, gen, sim)` (static, voxel.cpp) builds a chunk's whole water mesh (callers:
`water.water-mesh`). `dens` is the chunk's terrain density with edits, S^3 samples, S = `CHUNK_SIZE` + 2; `gen` says
whether the node spans the sea radius or may hold inland water (`GeneratedWaterOf`); `sim` is a `ChunkSampler` over
the current snapshot.

**Per kind 0-7** (a kind runs if the sampler's kind mask has it; kind 0 also if generated water may be here):
1. **Density** at every sample (`water.water-density-iso`): `sim.density` where a published brick covers the point,
   else the generated level (kind 0) or "dry". Generated water is also dry where the original ground stands more than
   `max(1 m, 2 strides)` above the sample (#1590). A column whose wet cells are all `kStatic` water and not dug counts
   as generated even inside a brick, and so does a dry undug column in a brick holding such water (#1590) (kind 0 only;
   `generatedColumn`, #1091; `RAYLIBGAME_SHORE_SIM=1` turns that off).
2. **Coarse-first sampling** at level 0 (#381), and at any level when only generated water is here (#4898): exact samples on every other lattice line; a 2-sample block whose
   corners are all on one side, 0.25 m or more from the surface, is interpolated; only the other blocks are sampled in
   full and marched. At level 0 the triangles match the full sweep's.
3. **Marching cubes** at `ISO_LEVEL`; a kind with no wet or no dry sample is skipped.
4. **Shore clip** (#423): triangles are cut where their edges cross the terrain's iso level in `dens`.
5. **Placed blocks** (#1773, stride <= 1 m, simulated kinds): triangles are cut out of open 0.5 m plot cells beside a
   whole block when neither they nor their side and lower neighbours hold a wet fluid cell's middle.
6. **Per-triangle culls** by its centre: under land; simulated water with ground within `kSkin` = 0.02 m below
   (the same awake or asleep, #3420; skipped with `RAYLIBGAME_WATER_FILM_DRAPE=1`); generated water under original ground (caves) or steeper than about
   45 degrees (#613). A kind other than water is never drawn outside published bricks.
7. **Vertices** (16-bit indices: a kind that would pass 65535 vertices in the mesh is dropped alone):
   - position: chunk-local metres;
   - normal: radial for generated water; for simulated water the density gradient, replaced by the column
     height-field slope on gentle surfaces (#2493) and blended to radial when near level (#696);
   - `waterDepth` (texcoord): x = depth in m (simulated: column depth, counted up to 8 m; the 0.3 m floor applies
     only with thickness shading off - `thicknessShading` static in voxel.cpp, on unless `RAYLIBGAME_WATER_THICKNESS=0`,
     `depth = std::max(thicknessShading ? 0.0f : 0.3f, sim.depthBelow(bp, kind))`, #3446; generated: signed, at least
     -2; a simulated water (kind 0) vertex in a chunk that also has generated water is floored at its height above sea
     level minus the original ground, #382), y = kind, + 0.25 for an undisturbed generated vertex,
     + 0.125 for a top surface handed to the height surface (#3453), + 16 for no sun in Minimal (#4881);
   - `waterFlow` (colour, 8 bits each): rgb = direction * 0.5 + 0.5, a = speed / 4 m/s. Simulated: the solver's
     published column flow (`ChunkSampler::simFlow`), else Manning down the slope (n = 0.03, at most 4 m/s) - the
     Manning estimate runs only while `sim.moving` holds (#3417), and `simFlow` returns true with speed 0 wherever a
     brick publishes a flow map, even a zeroed one: published-but-zero flow means a still arrow, never the Manning
     fallback. Averaged over about 1 m and faded where neighbours disagree (#2493), tilted downhill on steep surfaces
     (3 m/s at vertical, #677). Generated river water, and simulated water slower than 0.05 m/s on a river, take the
     river's direction at up to 1 m/s (#361, #1121).

**Levels of detail.** `ChunkSampler` blends the four nearest columns only when the chunk's sample box diagonal is under
70 m (levels 0-2); coarser nodes read one column per sample. `MeshChunkWater` adds no skirts and stitches
nothing between nodes: overlapping copies are hidden by the chunk clip and the water stencil
(`water.water-shader`). `AddLodSkirts` extends the terrain mesh only, not water.

**A/B switches** ("0" = old): `RAYLIBGAME_WATER_COARSE`, `RAYLIBGAME_FLOW_SURFACE`,
`RAYLIBGAME_WATER_HF_NORMAL`, `RAYLIBGAME_WATER_FLOW_MEAN`, `RAYLIBGAME_SETTLED_RIVER_FLOW`.

**Why.** One density gives one seamless surface; each cull answers a seen artefact (spikes on drained ponds, water
lining caves).

**Do not:** change the texcoord or colour encoding without `resources/water.vs`; add a 9th kind (mask and loops stop
at 8); change steps 1-6 without a capture; add locks or shared mutable state (`water.water-mesher-threads`).
