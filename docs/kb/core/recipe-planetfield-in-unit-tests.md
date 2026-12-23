---
id: core.recipe-planetfield-in-unit-tests
title: PlanetField is bare-constructible in unit tests
kind: recipe
area: core
topics: [unit-tests, terrain]
sources: ["src/engine/voxel.h:PlanetField::PlanetField", "src/engine/undergroundsites.cpp", "src/engine/voxel.h:DensityField", "src/engine/world.cpp:Planetoid::densityAt"]
paths: [src/engine/voxel.h, src/engine/voxel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-factcheck-5495
status: draft
---
`PlanetField(unsigned seed, float radius, bool moon)` (src/engine/voxel.h) needs no world, body or save. A unit test can build one (precedent in undergroundsites.cpp:
`PlanetField f(42u, 32000.0f, false);`) and call `elevation()`, `waterElevation()`, `material()`. A moon field (third argument true) makes `waterElevation` return
`kNoWater` deterministically: a world-free test for water-level helpers.

For a custom surface, derive a small struct from `DensityField` (pure virtuals: `baseDensity`, `material`, `fallbackUp`,
`maxRadius`; `seaLevelRadius` defaults to 0) and assign `body.field = std::make_shared<Stub>()` on a `Planetoid` (it has no default
constructor: give name, world position, rotation, scale, seed, radius).
`Planetoid::densityAt` then reads the stub (the fresh `edits` add 0), so ground scans run without worldgen.
