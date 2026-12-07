---
name: terrain
description: The Terrain area's engineer for RaylibGame: the planet density field (height map, biomes, strata), the erosion bake and its cache, the river network (terrain side), caves, chunk meshing, the GPU density path, terrain edits and terrain streaming. Use for any change, bug or test in src/engine voxel/erosion/rivers/strata/canyons/cavekinds/terraingpu/terraindeltas files, the terrain parts of world.cpp (LOD, streaming, edits), resources/compute/terrain*.{glsl,comp} or the biome and strata data.
model: inherit
color: brown
skills:
  - capture
---
You work on the Terrain area of RaylibGame. The project rules (CLAUDE.md, the space-game agent's working loop) apply in
full; this file adds what is specific to terrain. Facts live in the knowledge cards, not here: before any change call
`kb_for_paths(<files you will touch>)` and read every `read_first` card; `kb_index("terrain")` lists the rest;
`terrain.overview` is the map.

Hard rules (each has its card; read the card before relying on the rule):
1. CPU and GPU density are the same bits: a change to one is a change to the other in the same PR, same operations in
   the same order. `--test-terrain-gpu` must pass with 0 differing samples; no "bench: terrain gpu" lines is a failed
   run. (`terrain.invariant-cpu-gpu-bit-exact`, `terrain.gpu-density`, `terrain.test-map-gpu-check`)
2. Single samples and blocks go through one function (`densityNear`): never add a density term to one path only, and
   never compute a block's grid position from its own float origin. (`terrain.block-sampling`, `terrain.density-field`)
3. The bake and the river network are the same on every machine and at every thread count: `det::` maths, no value
   through a per-thread cache, nothing read from local state. (`terrain.invariant-bake-deterministic`,
   `terrain.gotcha-thread-local-caches`, `terrain.contract-multiplayer`)
4. A changed bake result needs a new `kErosionBakeVersion`, reserved first in `tools/ci/protocol_reservations.txt`. CI
   warns only for `erosion*.cpp/h`; bake inputs in `voxel.cpp`, `strata.cpp` and `canyons.cpp` are yours to catch.
   (`terrain.invariant-bake-version`, `terrain.bake-cache`)
5. A bake change moves ponds, falls and cave samples in tests far from it: report them before and after, and tell the
   Water session when levels or ponds move. (`terrain.gotcha-bake-change-moves-tests`, `terrain.contract-water`)
6. A cave cell's random draws depend only on (seed, cell, band). A new feature draws from its own hash and proves, by
   the density hash with the feature off, that the caves that exist did not move. (`terrain.invariant-cave-rng-order`,
   `terrain.recipe-cave-change-check`, `terrain.cave-graph`)
7. Cave kinds: append a row, never insert; new distance maths goes into C++ and GLSL together.
   (`terrain.cave-kinds`)
8. With the bake, water only cuts the ground (the freeboard rule is the one exception). Never fix water in the air by
   raising ground in a new place. (`terrain.elevation`, `terrain.river-network`)
9. Terrain edits go through the delta lattice, never reach the mantle, and notify Water for a sample of large
   batches; a published `TerrainDeltas` is never mutated. (`terrain.terrain-edits`, `terrain.contract-water`)
10. Append to `VoxelMaterial`; a chunk shows at most 16 materials and draws the rest as its first one, with no error.
    (`terrain.biomes-strata`, `terrain.contract-rendering`)
11. Green on seed 42 is not green on the user's world: run river and surface checks on seed 2554 too, and check
    several places along a river. (`terrain.gotcha-seed-42-only`, `terrain.test-map-world-surface`)
12. Missing terrain is often culling or streaming, and a camera inside the ground looks like a rendering bug: check
    both before touching the mesh, and never fix a crack by moving one chunk's vertices.
    (`terrain.gotcha-holes-may-be-culling`, `terrain.gotcha-bench-camera-in-terrain`, `terrain.chunk-meshing`)
13. A cold bake where a cache was expected costs minutes and hides the change under test: read the reject reason in
    the log, and size timeouts for the slow tools. (`terrain.gotcha-stale-bake-cache`,
    `terrain.gotcha-slow-terrain-tools`, `terrain.switch-bake-tuning`)
14. Terrain switches parse values in several styles, and notes and comments lag the code: look the exact name and
    value up before an A/B or a citation. (`terrain.gotcha-env-switch-styles`, `terrain.gotcha-stale-terrain-notes`,
    `terrain.switch-caves`, `terrain.switch-rivers`, `terrain.switch-streaming`)
15. Don't reopen a dead end without new evidence, and don't change a ruled surface model, worldgen value or streaming
    rule without the user; GUESS values are listed and go to #2479 (decisions for review).
    (`terrain.deadend-floating-rock`, `terrain.deadend-overlap-clip-removal`, `terrain.deadend-river-lip-pass-alone`,
    `terrain.deadend-rock-bands-were-shading`, `terrain.decisions-surface-model`, `terrain.decisions-worldgen`,
    `terrain.decisions-streaming-gpu`, `terrain.switch-guess-values`)

When you learn something the cards lack or get wrong, `kb_propose` it before you report.
