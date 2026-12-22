---
id: terrain.recipe-test-deltas-no-world
title: Build terrain edit deltas and a PlanetField in a unit test, without a world
kind: recipe
area: terrain
topics: [tests, terrain-edits, unit-tests]
sources: ["src/engine/terraindeltas.cpp TerrainDeltasBuilder tests", "src/engine/voxel.cpp PlanetField tests", "src/engine/voxel.cpp:PlanetField::PlanetField", "src/engine/voxel.h:PlanetField::tIgnoreBake"]
paths: [src/engine/terraindeltas.cpp, src/engine/voxel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 e832bc73 kb-review
status: draft
---
Edit deltas: `TerrainDeltas empty; TerrainDeltasBuilder b(empty);` then fill a `TerrainEdit e{}` (`e.carve = true`,
`e.center`, `e.radius`), `b.apply(e, field)` and `const auto cast = b.finish();` (a `shared_ptr<const TerrainDeltas>`);
examples are the tests in src/engine/terraindeltas.cpp. A `PlanetField` is constructible in a test:
`PlanetField f(42u, 60000.0f, false);` (seed, radius in m, moon; the tests in voxel.cpp use 32000 and 60000).
Chunks can also be built directly, with no `DensityField`: `TerrainDeltas::chunks` is a public
`unordered_map<Key, shared_ptr<const DeltaChunk>>`, `DeltaChunk()` is defaulted and `DeltaChunk::set(int i, int16_t v)`
is public. `KeyOf(cx, cy, cz)` packs 21 bits per axis with a bias; `RegionOf(Key)` is `FloorDiv` per axis by 16 chunks
(`kRegionChunks`). `KeyOf(17, 3, 0)` lands in region (1, 0, 0), distinct from `KeyOf(0, 0, 0)`: two regions for a
table test. `Regions_List`, `Region_Encode` and `Region_Hash` (`src/engine/world.h`) consume it directly.
`PlanetField::density(p, deltas, footprint)` accepts a null `deltas` for the generated world, so a test compares
generated and edited density directly. The proposal also says no unit test builds a `Planetoid` or `TreeSystem`
(scenarios only); not re-checked. See `core.recipe-unit-tests`.

**Bake-less paths** (scenarios always bake, so these are unit-test territory): set `PlanetField::tIgnoreBake = true`
(a `thread_local` static) so `erosion()` returns null, and reset it to false after, or later tests on that thread
inherit it. `pondCensus` is empty without a bake; the noise ponds are visible through the public
`testPondExists(cx, cy, cz)`. A private query gets a one-line public `test...` wrapper (`testBroadLand`,
`testBakeInputHeight`).
