---
id: water.invariant-sea-not-in-waterelevation
title: PlanetField::waterElevation covers inland water only; the sea is separate
kind: invariant
area: water
topics: [sea, lakes, queries]
sources: ["src/engine/voxel.cpp:PlanetField::waterElevation", "src/engine/voxel.h:PlanetField::kNoWater", "src/engine/voxel.h:seaLevelRadius", "src/engine/voxel.cpp:GeneratedWaterOf"]
paths: [src/engine/voxel.h, src/engine/voxel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
`PlanetField::kNoWater` (-1e9f) is a member: qualify it. `waterElevation(dir)` covers inland water only (lakes, rivers,
ponds) and returns kNoWater for moon or sandbox fields. The sea surface sits at `seaLevelRadius()` (0 for moon or sandbox,
else the radius) and `elevation(dir)` is signed: negative = below sea level = sea. A "nearest water surface" search must
check both. Do not add the sea to waterElevation.
