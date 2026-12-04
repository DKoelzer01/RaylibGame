---
id: terrain.contract-rendering
title: Terrain and rendering: the chunk mesh, the arena and the material palette
kind: contract
area: terrain
areas: [terrain, lighting]
topics: [contract, rendering, meshing, materials, arena]
sources: [src/engine/terrainarena.h, src/engine/terrainarena.cpp:kPaletteSlots, src/engine/voxel.h:ChunkMeshData, src/engine/voxel.h:ArenaPacked, src/engine/voxel.cpp:AddLodSkirts, "#480", "#1603", "#243", "#134", "#910"]
paths: [src/engine/terrainarena.h, src/engine/terrainarena.cpp, src/engine/voxel.h, src/engine/voxel.cpp, resources/compute/chunk_cull.comp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b5be3c6c terrain-verify
status: draft
---
**Terrain hands over** one `ChunkMeshData` per node (built on a worker):
- positions relative to the node's origin, in voxels; normals; `indices` (16-bit range: a mesh over 65,535 vertices
  sets `overflow` and is dropped with a log line);
- material weights for ids 0-7 (`colors` 0-3, `texcoords` 4-5, `texcoords2` 6-7) and `matIds`, one material id
  (0-255) per vertex; `tangents` hold sky exposure; `occlusion`;
- water surfaces, translucent ground (`trans*`, only at strides <= 2 m, #2581) and grass (finest level only);
- LOD skirts on levels >= 1 (`terrain.chunk-meshing`).

**The arena** (`src/engine/terrainarena.h`): all chunk meshes live in one shared arena, drawn once per pass per body; each chunk owns
ranges and a slot in a chunk table. `TerrainArena_Pack` (any thread) builds `ArenaPacked`: packed attributes,
positions, indices and a per-chunk **palette of up to 16 materials** (`kPaletteSlots`, #480).
`TerrainArena_Upload` runs on the main thread. Per pass, `TerrainArena_Queue(alloc, clip,
fade)` then one `TerrainArena_Flush`: `chunk_cull.comp` places, culls (frustum, shadow column, Hi-Z) and writes
the indirect commands for one `glMultiDrawElementsIndirect`. `TerrainArena_MaybeShrink` compacts an arena under
40% used for 5 s (#1603). `RAYLIBGAME_ARENA=0` switches the arena off (A/B).

**Rendering promises**: chunks are drawn from these buffers unchanged; `fade` is the LOD cross-fade (#243); culling
never changes geometry (a missing chunk is a culling question first, `terrain.gotcha-holes-may-be-culling`).

**Rules for a terrain change**
- A chunk that would use more than 16 materials: what the pack does then was not checked; watch
  `TerrainArena_PaletteUse` when adding materials to one biome.
- New per-vertex data needs the pack format, both vertex shaders (`lighting.vs`, `depth.vs`) and the Lighting
  session.
- Append to `VoxelMaterial`; ids are stored in saves and palettes.
- Collision never reads the mesh.
