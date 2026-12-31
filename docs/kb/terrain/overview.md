---
id: terrain.overview
title: Terrain on one page
kind: overview
area: terrain
topics: [terrain, density, erosion, rivers, caves, streaming, gpu]
sources: [src/engine/voxel.h:PlanetField, src/engine/voxel.cpp:PlanetField::densityNear, src/engine/world.cpp:RequestNode, src/engine/world.cpp:UpdateLod, src/engine/erosion.h:PlanetErosion, src/engine/rivers.h:RiverNetwork, src/engine/terraingpu.h, "docs/notes/architecture.md#Erosion", "decisions.md 2026-12-25"]
paths: [src/engine/voxel.h, src/engine/voxel.cpp, src/engine/world.cpp, src/engine/erosion.cpp, src/engine/rivers.cpp, src/engine/terraingpu.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Terrain
status: reviewed
---
**Going forward (user, 2026-12-25):** all landforms, rivers and caves come out of one multi-pass bake; the parts below are today's code until that new stack replaces them. Build nothing new the old way: no landform added at run time.
Ruling: docs/notes/decisions.md "Terrain: every landform comes out of one bake, in several passes"; plan: `claude-media/notes/terrain/2026-12-25-bake-plan.md`.

Terrain is a density function, not stored voxels. A point is solid where density >= `ISO_LEVEL` (0.5); density falls
`DENSITY_GRADIENT` (0.25) per metre going up (the header comment says "per voxel"; `densityNear` applies it to metres); one voxel is `kVoxelSize` = 0.25 m (`src/engine/voxel.h`). Only the
player's edits are stored (`terrain.terrain-edits`).

**The parts, in the order a chunk passes through them**
1. **The field** (`src/engine/voxel.h:PlanetField`, a `DensityField`): `density(p) = baseDensity(p) + edits`. A planet's
   base density is a height map (`PlanetField::elevation`) plus 3D features near the surface: caves, rock features,
   floating islands (`terrain.density-field`, `terrain.elevation`). Asteroids use `PlanetoidField`.
2. **The erosion bake** (`src/engine/erosion.h:PlanetErosion`): a planet-wide height grid eroded once per world
   (minutes), cached beside the save (`terrain.erosion-bake`, `terrain.bake-cache`). `elevation` reads it.
3. **Rivers** (`src/engine/rivers.h:RiverNetwork`): built from the bake's final drainage, stored in a `.rivers` file
   beside the bake; they cut channels and valleys into `elevation` (`terrain.river-network`). The water itself is the
   Water area (`water.generated-water`).
4. **Caves** (`src/engine/voxel.cpp:CaveCell`): a graph of passage segments per 256 m cell and depth band, carved in
   `densityNear` (`terrain.cave-graph`, `terrain.cave-kinds`).
5. **Blocks**: a chunk samples (CHUNK_SIZE + 4)^3 densities, `CHUNK_SIZE` = 32. The CPU first builds a height grid for
   the block (`PlanetField::prepareBlock`); the densities then come from the GPU compute shader
   (`resources/compute/terrain_density.comp`) or the CPU twin (`PlanetField::sampleBlock`). Both must give the same
   bits (`terrain.block-sampling`, `terrain.gpu-density`, `terrain.invariant-cpu-gpu-bit-exact`).
6. **Meshing**: marching cubes over the block plus materials, grass, water surfaces and LOD skirts
   (`BuildChunkMesh` / `BuildChunkMeshFromBase`; `terrain.chunk-meshing`); the mesh goes to the
   renderer through the mesh arena (`terrain.contract-rendering`).
7. **Streaming and LOD** (`src/engine/world.cpp`): an octree of `NodeKey{level,x,y,z}` per body; `UpdateLod` picks nodes
   by distance, `RequestNode` queues builds, `worldUpdate` uploads results (`terrain.streaming-lod`).

**Threads.** `UpdateLod`, the GPU pump (`TerrainGpu_Pump`) and uploads run on the main thread. Height grids, CPU
density and meshing run on the job workers (`JobTag::ChunkPrep`, `JobTag::ChunkMesh`). The bake runs once on its own
thread during world creation, before the field is shared (`terrain.erosion-bake`). After that the field
is read-only; caches inside it (grid nodes, cave cells) are sharded and locked.

**Entry points.** World creation: `src/engine/world.cpp:generateWorld` -> `PlanetField::bakeErosion`. Per frame:
`worldUpdate` -> `UpdateLod` -> `RequestNode`. Edits: `ApplyTerrainEdits`. Queries from gameplay: `RaycastTerrain`,
`PlanetField::elevation`, `waterSourceAt`, `nearestCaveMouth` (`terrain.contract-gameplay-queries`).

**Data files.** `resources/compute/terrain.glsl` (the shader port of the noise terrain), `terrain_density.comp`,
`terrain_test.comp`; biome variants in the biome data read by `BiomeVariants_Parse` (`terrain.biomes-strata`);
materials in `terrain_materials.txt`.

**What not to assume.** Erosion is on by default (`gErosionPrototype`); the old noise terrain exists only as the A/B
`RAYLIBGAME_EROSION=0`. A/B switches are not fallbacks (`terrain.decisions-streaming-gpu`). Any change to height or density maths
has a shader twin and usually a bake version (`terrain.invariant-bake-version`). Tests: `terrain.test-map-where-they-run`.
