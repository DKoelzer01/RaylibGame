---
id: terrain.chunk-meshing
title: From a density block to a chunk mesh
kind: subsystem
area: terrain
topics: [meshing, marching-cubes, lod, seams]
sources: [src/engine/cubemarch.h:marchCube, src/engine/voxel.h:ChunkMeshData, src/engine/voxel.h:NodeKey, src/engine/voxel.cpp:AddLodSkirts, src/engine/voxel.cpp:ChunkBlockOf, "#2370", "#679", src/engine/world.cpp:RequestNode, src/engine/worldtypes.h:Planetoid, src/engine/conjurefield.cpp]
paths: [src/engine/voxel.cpp, src/engine/voxel.h, src/engine/cubemarch.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Terrain
status: reviewed
---
A node (`NodeKey{level,x,y,z}`) covers `CHUNK_SIZE << level` voxels per axis (32 cells at its own stride;
`stride = kVoxelSize * 2^level`, so level 0 is 8 m wide, level 7 is 1,024 m). A chunk meshes CHUNK_SIZE + 1 cells, one
cell of overlap toward its +x/+y/+z neighbours.

Two entries build `ChunkMeshData`:
- `BuildChunkMesh`: samples the block on the CPU, then meshes.
- `BuildChunkMeshFromBase`: meshes a block whose base densities came back from the GPU (`terrain.gpu-density`); it
  adds the edits and materials on the CPU.

Meshing is marching cubes (`src/engine/cubemarch.h:marchCube`) at threshold `ISO_LEVEL`. Vertices are shared through a
per-chunk edge cache. Seams line up because neighbouring chunks sample identical densities on their shared face, not
because meshes are stitched. Normals are central differences of the block (hence E = CHUNK_SIZE + 4 samples).

`ChunkMeshData` also carries material weights (ids 0-7) and a per-vertex material id (`matIds`; the arena packs a
per-chunk palette of up to 16, `terrain.contract-rendering`), grass (finest level only), the water surfaces (`BuildChunkWater`, see `water.mesh-chunk-water`), translucent ground (ManaField) and
`overflow`: a mesh over 65,535 vertices is dropped.

LOD skirts (#2370): on levels >= 1 every open mesh edge on a node face gets a strip pushed 2 cells into the ground, to
cover gaps toward a neighbour one level coarser. Not on level 0 (walkable ground, collision and grass stay as they
are). A/B: `RAYLIBGAME_LOD_SKIRTS=0`.

What not to do: do not fix a crack by moving vertices of one chunk; find why the two chunks' samples differ
(`terrain.block-sampling`). Do not let collision use anything other than the density field: collision reads the CPU
field, never the mesh.

**Which body** (#2868): `ChunkMeshData::planetoidId` is `Planetoid::id`, the never-reused per-run handle set in
`RequestNode` (`src/engine/world.cpp`), not `Planetoid::netId`. A registry that stores both (`conjurefield.cpp`) is looked up from
chunk data by the `id` (`ConjuredField_InBox`), not the netId.
