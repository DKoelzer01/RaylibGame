---
id: terrain.deadend-rock-bands-were-shading
title: Underground 2 m bands were shading, not the rock field
kind: deadend
area: terrain
areas: [terrain, rendering]
topics: [strata, rendering, underground]
sources: ["#2517", src/engine/strata.h:Strata_RockAtDepth]
paths: [src/engine/strata.cpp, src/engine/terrainlayers.cpp]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 b5be3c6c terrain-verify
status: draft
---
Symptom (#2517): underground rock showed uniform sheets about 2 m thick with dark seams.

First assumption: the rock material field is banded by height. Part of the fix did go there: underground rock is now
a 3D field (`PlanetField::rockTypeAt`, `Strata_RockAtDepth`; unit test `Strata.UndergroundRockIsA3DField`).

But the regular 2 m stripes had a second cause outside the rock field: the lighting shader tinted buried rock in
beds every 1.9 m of radius with 45% dark seams, and the stone texture had level stripes. Both were fixed on the
rendering side (unit test `TerrainLayers.StoneHasNoLevelBands`).

Lesson: for a pattern at a fixed spacing in the look of rock, check the shader and the texture before changing the
material field. Changing `Strata_*` changes the bake input and needs a bake version
(`terrain.invariant-bake-version`); a shader fix does not.

Related ruling: equal bed thickness reads as terraces, which the user rejected (#543, #2064).
