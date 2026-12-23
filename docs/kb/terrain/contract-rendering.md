---
id: terrain.contract-rendering
title: "Terrain and rendering: the chunk mesh, the arena and the material palette"
kind: contract
area: terrain
areas: [terrain, lighting]
topics: [contract, rendering, meshing, materials, arena]
sources: [src/engine/terrainarena.h, src/engine/terrainarena.cpp:kPaletteSlots, src/engine/voxel.h:ChunkMeshData, src/engine/voxel.h:ArenaPacked, src/engine/voxel.cpp:AddLodSkirts, "#480", "#1603", "#243", "#134", "#910", src/engine/terrainarena.cpp:TerrainArena_Flush, src/engine/terrainarena.cpp:TerrainArena_Queue, "#939", "#4852"]
paths: [src/engine/terrainarena.h, src/engine/terrainarena.cpp, src/engine/voxel.h, src/engine/voxel.cpp, resources/compute/chunk_cull.comp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Terrain
status: reviewed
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
`TerrainArena_Upload`, `TerrainArena_Free`, `_Queue` and `_Flush` run on the main thread (the arena's state has no
lock; only `_Pack` is safe on workers). Per pass, `TerrainArena_Queue(alloc, clip,
fade)` then one `TerrainArena_Flush`: `chunk_cull.comp` places, culls (frustum, shadow column, Hi-Z) and writes
the indirect commands for one `glMultiDrawElementsIndirect`. `TerrainArena_MaybeShrink` compacts an arena under
40% used for 5 s (#1603). `RAYLIBGAME_ARENA=0` switches the arena off (A/B).

**Rendering promises**: chunks are drawn from these buffers unchanged; `fade` is the LOD cross-fade (#243); culling
never changes geometry (a missing chunk is a culling question first, `terrain.gotcha-holes-may-be-culling`).

**Rules for a terrain change**
- A chunk with more than 16 materials: `TerrainArena_Pack` gives slots in order of first use and draws every later
  material as slot 0 (the chunk's first material). No error and no log: just the wrong look. Seed 42 has at most 7
  in a chunk (the comment on `kPaletteSlots`). `TerrainArena_PaletteUse` counts chunks per number of materials
  (bucket 16 = 16 or more): read it when adding materials to one biome or cave region.
- New per-vertex data needs the pack format, both vertex shaders (`lighting.vs`, `depth.vs`) and the Lighting
  session.
- Append to `VoxelMaterial`; ids are stored in saves and palettes.
- Collision never reads the mesh.

**The chunk table** (#939, #4852): table writes (`WriteTable`: upload, `_Queue` on a clip or fade change, compaction) go
to a CPU shadow; `TerrainArena_Flush` uploads the dirty range with one `glBufferSubData` before the cull dispatch,
which is the table's only GPU reader. During an LOD cross-fade every fading chunk rewrites its entry each frame: the
profiler counter "arena fade table writes" counts them.
