---
id: lighting.contract-terrain
title: Contract: Lighting and Terrain share the terrain mesh and shader
kind: contract
area: lighting
areas: [lighting, terrain]
topics: [terrain, shaders, gpu, bit-exact]
sources: [src/engine/scene.cpp:Scene::applyLightingShader, src/engine/voxel.cpp, resources/lighting.fs, resources/compute/terrain_density.comp, "docs/notes/testing.md GPU gate", "#2785", "#2771", "handoff 2026-12-01 Lighting"]
paths: [resources/lighting.fs, resources/lighting.vs, src/engine/voxel.cpp, resources/compute/terrain_density.comp]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
**Terrain owns** the density function, materials per voxel, meshing and edits (`voxel.cpp`, `terrain_density.comp`), and what a material is.

**Lighting owns** how the mesh is lit and coloured (`lighting.vs/.fs`), streaming and LOD of the built nodes, the baked sky-light term's use, and the translucent path for translucent materials.

**The bit-exact rule.** The GPU density path must give the same terrain as the CPU path: the runner's `--test-terrain-gpu` gate. So:
- A change that alters only fragment colour (a tint, a glow, a new uniform read in `lighting.fs`) is safe.
- A change that moves vertices, changes density, or changes what the compute shader outputs must be proven bit-exact on the runner. This is why the planned world-taint look is designed as colour only, never vertices (from the Lighting handoff).

**Material looks (#2785).** One data row per terrain material. `Scene::applyLightingShader` uploads the table as uniforms `matSurface`, `matMul`, `matOver`, `matGlow`, `matCount` (and the ore table) every time the terrain shader loads. A new material needs its row, or it draws with defaults.

**Sky light** is baked per vertex at meshing (`lighting.sky-light-ambient`): a lighting change there is a meshing change and re-meshes the world.

**Translucent terrain** (the mana field) only fills air and never changes the ground it touches (user ruling, `lighting.decision-render-rulings`).

**LOD seams and skirts** (`RAYLIBGAME_LOD_SKIRTS`, `visual/far-seams`) sit on the boundary: mesh generation is Terrain's, the far view is Lighting's. Ask the coordinator when ownership of a change is unclear.

**Do not:** edit `terrain_density.comp` for a visual effect. See also `water.contract-terrain`.
