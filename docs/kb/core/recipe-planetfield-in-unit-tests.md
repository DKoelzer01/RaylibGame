---
id: core.recipe-planetfield-in-unit-tests
title: PlanetField is bare-constructible in unit tests
kind: recipe
area: core
topics: [unit-tests, terrain]
sources: ["src/engine/voxel.h:PlanetField::PlanetField", "src/engine/undergroundsites.cpp"]
paths: [src/engine/voxel.h, src/engine/voxel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
`PlanetField(unsigned seed, float radius, bool moon)` (src/engine/voxel.h) needs no world, body or save. A unit test can build one (precedent in undergroundsites.cpp:
`PlanetField f(42u, 32000.0f, false);`) and call `elevation()`, `waterElevation()`, `material()`. A moon field (third argument true) makes `waterElevation` return
`kNoWater` deterministically: a world-free test for water-level helpers.
