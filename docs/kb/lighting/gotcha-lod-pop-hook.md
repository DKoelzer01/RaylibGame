---
id: lighting.gotcha-lod-pop-hook
title: "gScenarioDrawTerrain: prevDrawList is only kept while the hook is set and can hold freed chunks"
kind: gotcha
area: lighting
topics: [lod, streaming, scenarios]
sources: [src/engine/worldtypes.h:gScenarioDrawTerrain, src/engine/world.cpp:UpdateLod, src/engine/world.cpp:Planetoid::draw, tests/scenarios/terrain_lod_pop.cpp, "#4834"]
paths: [src/engine/world.cpp, src/engine/worldtypes.h, tests/scenarios/terrain_lod_pop.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 83a98d1e kb-review-3893
status: draft
---
A scenario draws another terrain chunk list through `gScenarioDrawTerrain(prevList, ctx)` (worldtypes.h): it returns a `const std::vector<Chunk*>*`, or nullptr for `drawList`.

Traps: `UpdateLod` copies `prevDrawList` only while the hook is set; every later re-selection overwrites it, and a still camera with nothing arriving does not re-select, so save the outgoing list once, at the camera jump. Its raw `Chunk*` can be freed by eviction: filter against `Planetoid::nodes` without dereferencing, and return nullptr if none are left (also covers another body's list). `SceneTarget_ReadHdr` in a step sees the last drawn frame: wait 2 frames after switching lists. Example: `terrain/lod-pop`.
