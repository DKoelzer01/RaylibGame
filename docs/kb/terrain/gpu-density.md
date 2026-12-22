---
id: terrain.gpu-density
title: The GPU density path
kind: subsystem
area: terrain
topics: [gpu, density, compute, determinism]
sources: [src/engine/terraingpu.cpp, src/engine/terraingpu.h:GpuBlockJob, resources/compute/terrain_density.comp, resources/compute/terrain.glsl, src/engine/voxel.h:kGpuCaveSegsMax, src/engine/world.cpp:RequestNode, "#238", src/engine/terrainarena.cpp, "#3040"]
paths: [src/engine/terraingpu.cpp, src/engine/terraingpu.h, resources/compute/terrain_density.comp, resources/compute/terrain.glsl, src/engine/voxel.cpp]
confidence: code-verified
supersedes: [terrain.switch-gpu-terrain]
verified: 2026-12-04 b86e3ffe Terrain
status: reviewed
---
Base densities of planet blocks are computed by a compute shader, `resources/compute/terrain_density.comp`
(`local_size_x` 64). The CPU still does the expensive, branchy part: per block it builds the height grid
(`prepareBlock`), the floating island list (`blockIslands`, up to 64) and the cave segment list (`blockCaveSegs`, up
to `kGpuCaveSegsMax` = 256). If any of the three fails, the block takes the CPU path (`BuildChunkMesh`).

What the shader gets per block (bindings 0 Grid, 1 Islands, 2 Out, 3 Blocks, 4 Caves): a block record (`BlockGpu`, 128 bytes, held by a `static_assert`); per
grid node 8 floats (elevation, 3D mask, f, wet, river, 3 unused); per cave segment 24 floats (6 vec4); per island
12 floats. The shader interpolates the surface from the grid and runs its copy of `densityNear`. The noise it needs
is the port in `terrain.glsl` (22 noise fields from `PlanetField::gpuNoiseParams`). The cave kind table in the shader
is generated from `src/engine/cavekinds.h` at shader load (`terrain.cave-kinds`).

Batching (`src/engine/terraingpu.cpp`): `TerrainGpu_Submit` queues jobs; `TerrainGpu_Pump` (main thread, each frame)
launches batches of up to 32 blocks (`kMaxBlocks`), 2 batches in flight (`kSlots`), background blocks 8 a batch while
throttled, and reads results back through a ring of persistent mapped buffers. Uniforms are set on every dispatch (a
cache keyed on the field's pointer went stale when an address was reused, #238).

Self-check: the first block of each field's first batch is compared with CPU `sampleBlock` by `memcmp` (the same
bits, no tolerance). On any difference the log says "GPU density differs from the CPU on this driver: density blocks
back on the CPU" and the GPU path is disabled for every field (one flag for all).

**Dead fences** (#3040): a failed `glFenceSync` (null) or `GL_WAIT_FAILED` is not "pending". `FinishOnCpu` redoes the
slot on the CPU and disables the GPU path; `terrainarena.cpp:FenceRetired` retires such a staging span. The headless
null driver always signals, so only the state function is unit-testable.

**Switches** (read in `terraingpu.cpp` unless said):
- `RAYLIBGAME_GPU_TERRAIN=0`: density blocks on the CPU. An A/B and debugging switch, not a supported fallback
  (OpenGL 4.3 is required; decisions.md 2026-11-13).
- `RAYLIBGAME_GPU_VERIFY_ALL=1`: every GPU block is compared with the CPU (`memcmp`); at exit it prints "bench: terrain gpu
  verify: N blocks checked, M differ from the CPU". Slow (about 20 FPS, unverified). Use it on a short flight after
  a density change: it covers the blocks the game really builds.
- `RAYLIBGAME_GPU_READBACK_COPY`: the older readback by copy.
- `RAYLIBGAME_GPU_DENSITY_MS` (read in `world.cpp`): per-frame budget for density batches, default 2.0 ms (GUESS).
- `RAYLIBGAME_CAVE_WALLS=0` (read in `voxel.cpp` and passed to the shader): cave walls as first merged; default 1.

Bit-exactness tools in `terrain.glsl`: `precise` variables, and `xdiv` / `xsqrt` for IEEE-rounded division and square
root. The C++ side builds with `-ffp-contract=off` and without `-ffast-math`.

Stale comments in `terrain_density.comp` (do not trust them): "5 per segment" (it is 6 vec4) and the second grid vec4
called "unused" (its x is the river weight).

Rule: `terrain.invariant-cpu-gpu-bit-exact`. Test: `terrain.test-map-gpu-check`.
