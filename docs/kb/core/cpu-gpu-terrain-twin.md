---
id: core.cpu-gpu-terrain-twin
title: Terrain density has a CPU version and a GLSL twin: change both, bit for bit
kind: invariant
area: core
areas: [core, terrain]
topics: [determinism, terrain, gpu, bit-exact]
sources: [src/engine/voxel.cpp:PlanetField::caveDistance, src/engine/terraingpu.cpp, resources/compute/terrain.glsl, resources/compute/terrain_density.comp, "docs/notes/architecture.md Erosion", "docs/notes/architecture.md Caves", src/space/main.cpp, tools/sandbox.sh, CMakeLists.txt, .github/CI.md]
paths: [src/engine/voxel.cpp, resources/compute/terrain.glsl, resources/compute/terrain_density.comp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
The terrain density is computed on the CPU (`PlanetField` in src/engine/voxel.cpp) and on the GPU (`resources/compute/terrain.glsl`,
`terrain_density.comp`). The two must agree **bit-exactly**: chunks built on either path must meet without cracks, and
collision (CPU) must match what is drawn.

Named twins in docs/notes/architecture.md: the 3D band's `Column3D` (mask, f); all cave carving,
`PlanetField::caveDistance` and its twin in terrain.glsl ("change both together").

The check: `game.exe --seed 42 --bench 1 --test-terrain-gpu` (the flag exists in main.cpp). It needs a real GPU: run it
on the runner or with `tools/sandbox.sh '$GAME --seed 42 --bench 1 --test-terrain-gpu'`, not on the null GL.

Also: any erosion bake code change bumps `kErosionBakeVersion` (`core.versioned-numbers`).

Both shader files are in `resources/compute/`; `terraingpu.cpp` loads `terrain_density.comp`. The terrain area owns the detail.

If broken: cracks or steps between chunks, or the player collides with ground that is not drawn.
