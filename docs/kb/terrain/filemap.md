---
id: terrain.filemap
title: Which files hold the terrain
kind: filemap
area: terrain
topics: [terrain, files]
sources: [src/engine/voxel.h, src/engine/voxel.cpp, src/engine/world.cpp, src/engine/erosion.h, src/engine/rivers.h, src/engine/cavekinds.h, src/engine/terraindeltas.h, src/engine/terraingpu.cpp, src/engine/cubemarch.h, tools/ci/gpu_changes.sh, src/engine/world.cpp:generateWorld]
paths: [src/engine/voxel.h, src/engine/voxel.cpp, src/engine/world.cpp, src/engine/erosion.h, src/engine/rivers.h, src/engine/cavekinds.h, src/engine/terraindeltas.h, src/engine/terraingpu.cpp, src/engine/cubemarch.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Terrain
status: reviewed
---
All under `src/engine/` unless said.

- `voxel.h` / `voxel.cpp` (over 6,000 lines): constants (`kVoxelSize`, `ISO_LEVEL`, `DENSITY_GRADIENT`), `NodeKey`,
  `VoxelMaterial`, `Biome`, `TerrainEdit`, `DensityField` and its fields (`PlanetField`, `PlanetoidField`,
  `EmptyField`, `TerrainField`); elevation, `densityNear`, the cave graph (`CaveCell`, `CaveGraphDistance`), ponds,
  block sampling (`prepareBlock`, `sampleBlock`), `bakeErosion`, the river cache key (`RiverCacheKey`), chunk meshing
  (`BuildChunkMesh`, `BuildChunkMeshFromBase`, `BuildChunkWater`, `AddLodSkirts`).
- `cubemarch.h` / `cubemarchconsts.h`: `marchCube`, the marching cubes tables.
- `cavekinds.h`: the cave kind table `kCaveKinds` and `CaveKinds_Glsl()` (the shader copy is generated from it).
- `erosion.h` / `erosion.cpp`: `PlanetErosion` (the bake), `ErosionParams`, `ErosionParamsKey`, `kErosionBakeVersion`,
  cache save/load. `canyons.*`: canyon grading before the bake.
- `rivers.h` / `rivers.cpp`: `RiverNetwork` (links, pieces, lakes, waterfalls, fall sites, the `.rivers` file).
- `strata.h` / `strata.cpp`: rock types, beds, faults, karst (`Strata_Column`, `Strata_RockAtDepth`).
- `biomevariants.h`: `BiomeVariantDef`, `BiomeVariantTable`, `BiomeVariants_Parse`.
- `terraindeltas.h`: the edit lattice (`TerrainDeltas`, `TerrainDeltasBuilder`).
- `terraingpu.h` / `terraingpu.cpp`: GPU density batches (`TerrainGpu_Submit`, `TerrainGpu_Pump`).
- `terrainarena.*`, `terrainlayers.*`: the mesh arena / material palette and the terrain textures (shared with
  rendering, `terrain.contract-rendering`). `terrainmaterial.*`: the material table. `oreveins.*`: deposits
  (`kVeinCell` 96 m). `underground.*`: the depth table.
- `detmath.h`: deterministic maths used by the bake, strata and rivers.
- `world.h` / `world.cpp`: `CHUNK_SIZE`, `LodSettings`, `UpdateLod`, `RequestNode`, `worldUpdate`, the preload ring,
  `ApplyTerrainEdits`, region files (`SaveRegionsFor`), `WorldFingerprint`, `generateWorld`, the bake cache paths.
- `SimplexNoise.*`: the noise both the CPU and the shader port use.
- Shaders: `resources/compute/terrain.glsl`, `terrain_density.comp`, `terrain_test.comp`.
- Tools and tests in `src/space/main.cpp` (`--test-terrain-gpu`, `--cave-stats`, `--cave-islands`,
  `--profile-density`, `--test-rivers`, `--test-caves`, `--test-dig-shape`); scenarios in `tests/scenarios/`
  (`caves_*.cpp`, `world_*.cpp`, `worldgen_*.cpp`, `terrain_*.cpp`).

`tools/ci/gpu_changes.sh` lists the files whose change makes CI run the GPU steps; a new terrain source file that
feeds density belongs in that list.

Production `PlanetField`s are built in one place, the `add` lambda in `generateWorld` (`src/engine/world.cpp`), which
a save load also runs and which holds the body's `WorldProfile`: apply per-body world-file settings to the field there.
