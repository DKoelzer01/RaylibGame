---
id: terrain.test-map-gpu-check
title: Tests that guard CPU/GPU and cross-platform bit-exactness
kind: test-map
area: terrain
topics: [gpu, determinism, tests, bit-exact]
sources: [src/space/main.cpp, resources/compute/terrain_test.comp, src/engine/voxel.cpp, src/engine/erosion.cpp, src/engine/cavekinds.cpp, src/engine/SimplexNoise.cpp, .github/workflows/selfhosted.yml, tools/ci/gpu_changes.sh, "#561"]
paths: [src/space/main.cpp, src/engine/voxel.cpp, src/engine/terraingpu.cpp, resources/compute/terrain_test.comp, .github/workflows/selfhosted.yml]
confidence: code-verified
supersedes: [terrain.gotcha-point-kernel-ignores-bake]
verified: 2026-12-04 b86e3ffe Terrain
status: reviewed
---
**`--test-terrain-gpu`** (`src/space/main.cpp`; runner: `game --seed 42 --bench 3 --test-terrain-gpu`; needs a
real GPU). Each part prints "bench: terrain gpu: ... -> PASS/FAIL"; the exit code is 0 only if all pass:
1. Points: 1,048,576 (odd ones within 5 km of the start, the rest anywhere; footprints 0-1,024 m; the last 32,768
   near swamp sites): `terrain_test.comp` against CPU `elevationBase`, every height within 1e-4 m (1e-3 m off NVIDIA for now, #4790).
2. Blocks: 240 blocks of (CHUNK_SIZE + 4)^3 at strides 0.25-64 m: CPU `sampleBlock` against
   `TerrainGpu_SampleBlock`, none over 1e-4.
3. Geodes: the first 12 within 1.5 km hollow at the centre, their blocks exact.
4. Up to 24 blocks under the band's floor at deep passages (#2744), blocks at the 6 nearest fault fissures, blocks
   and points on up to 8 swamp sites. A planet without fissures or swamps passes those parts.

**Trap (#561):** the point kernel ports only the noise terrain. The CPU side sets `PlanetField::tIgnoreBake`;
without it heights differed by 605 m. The shader has no bake, rivers, ponds or variants: they reach the GPU only
through the per-block grid, cave segments and island list.

CI runs the GPU steps only when `tools/ci/gpu_changes.sh` matches a changed file.

**Unit tests** (hosted CI, both platforms; goldens are constants in the tests):
`Voxel.TerrainSamplesMatchOneGoldenOnEveryPlatform`, `Voxel.BakeInputMatchesOneGoldenOnEveryPlatform`,
`DetMath.CloseToLibmAndTheSameBitsEverywhere`, `DetMath.TrigCloseToLibmAndTheSameBitsEverywhere`,
`SimplexNoise.Noise4IsBitIdenticalToNoise`, `Voxel.NeighbouringBlocksAgreeOnTheirSharedFace`,
`Voxel.BlocksUnderTheLowestGroundGetAGridAndTheSingleSamplesDensity`, `CaveKinds.TheGlslBlockReadsBackExactly`,
`ErosionBake.FieldsForTheBiomeAndTheirCache`.

A deliberate change to the noise terrain or the bake input changes a golden: update it in the same change and say so.

At runtime: the first-batch self-check and `RAYLIBGAME_GPU_VERIFY_ALL=1` (`terrain.gpu-density`). Host against
client: `tools/test_join.sh` (`terrain.contract-multiplayer`).

**The density golden** (`Voxel.TerrainSamplesMatchOneGoldenOnEveryPlatform`) hashes, with the bake ignored, the
elevation and `baseDensity` 2 m above and 3 m and 40 m below the ground in 24 directions. `rockFeature` and
`stoneField` run only near the surface, so a change to them may leave the hash alone or move it through the shallow
samples. The test prints "terrain probe hash": after a deliberate change copy that value into `kGolden`.
