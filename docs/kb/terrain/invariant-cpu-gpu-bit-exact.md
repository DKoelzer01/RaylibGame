---
id: terrain.invariant-cpu-gpu-bit-exact
title: CPU and GPU density are the same bits
kind: invariant
area: terrain
topics: [gpu, density, determinism]
sources: [src/engine/terraingpu.cpp, resources/compute/terrain.glsl, resources/compute/terrain_density.comp, src/engine/voxel.cpp:PlanetField::densityNear, CMakeLists.txt, "#561", src/engine/voxel.cpp:PondUnit, resources/compute/terrain.glsl:pondUnit]
paths: [src/engine/voxel.cpp, src/engine/SimplexNoise.cpp, src/engine/cavekinds.h, resources/compute/terrain.glsl, resources/compute/terrain_density.comp, CMakeLists.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Terrain
status: reviewed
---
For every planet block, the densities from `resources/compute/terrain_density.comp` equal the CPU's
`PlanetField::sampleBlock` bit for bit: the runtime checks are `memcmp` (`src/engine/terraingpu.cpp`).
`--test-terrain-gpu` is looser, 1e-4 per sample, and prints the exact count: read that count, a pass alone does not
prove the bits. The shader's noise terrain (`terrain.glsl`) matches `PlanetField::elevationBase` within 1e-4 m.

Why: meshes come from GPU blocks; collision, raycasts and gameplay read the CPU field. They must be one surface.

How it is kept: the shader repeats the CPU arithmetic "in the same order", with `precise` variables and
`xdiv` / `xsqrt`; C++ builds with `-ffp-contract=off` and no `-ffast-math` (`CMakeLists.txt`: results do not change with -O).

If broken: `--test-terrain-gpu` prints FAIL; at runtime the self-check (one block per field) logs "GPU density
differs from the CPU on this driver" and all blocks fall back to the CPU (slower streaming, no visible error). A
difference in a block the self-check did not sample goes unseen: `RAYLIBGAME_GPU_VERIFY_ALL=1` finds it.

A change to `densityNear`, `caveDistance`, the noise or the island maths is made in C++ and GLSL in the same change.
Test: `terrain.test-map-gpu-check`.

Random draws count too: `PondUnit` (CPU) and `pondUnit` (GLSL) advance the hash they are given, so the twins (ponds,
boulders, stones) must call it in the same order, the same number of times. One extra draw shifts every later value.
