---
id: terrain.contract-cutloose
title: "CutLoose_AfterCarve: flood-box geometry, caps, caller contract"
kind: contract
area: terrain
topics: [terrain-edit, voxels]
sources: [src/engine/cutloose.cpp:CutLoose_AfterCarve, src/engine/terraintool.cpp:TerrainTool_Stroke, src/engine/tools.cpp:DigRuleFor, src/engine/world.cpp:ApplyTerrainEdits, src/engine/world.cpp:generateWorld, "#4337", "#215"]
paths: [src/engine/cutloose.cpp, src/engine/cutloose.h, src/engine/terraintool.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-16 6cc15292 lw23-kb-card-1408
status: draft
---
`CutLoose_AfterCarve(field, deltas, centre, brushRadius)` (cutloose.cpp, #4337/#215) is a pure flood-fill over a DensityField: read-only, needs no Planetoid or world, `deltas` may be null. It samples a 0.5 m grid (kStep) over a box of half-width R = max(4*brushRadius, 3.0f) around `centre`, seeds from solid cells within brushRadius + kStep of centre, flood-fills 6-connected components.

It returns one 1.3 m radius (kCarveRadius) carve-sphere TerrainEdit per removed cell, in deterministic BFS order, plus the removed volume in m^3 (cells * 0.5^3; Planetoids spawn at scale 1.0, world.cpp:generateWorld) and the dominant VoxelMaterial.

Caller contract:
- Components touching the box boundary are "held by the world", never removed; components at or over 64 m^3 (kMaxLooseVolume) are ground slabs, left in place.
- `aborted` is true only past 4096 visited cells (kMaxVisited): edits empty, nothing carved - callers discard it on abort.
- `deltas` must already include the carve: ApplyTerrainEdits (world.cpp) folds edits into p.edits synchronously, so a pass right after ApplyTerrainEdit sees it; the async fold (FoldTerrainEditsAsync) publishes later.
- A dig stroke's brushRadius: r = MiningRadius()/p.scale (terraintool.cpp); a stone shovel on soft ground: rule radius 0.55 + 0.3*1 = 0.85 m before perk scaling (DigRuleFor, tools.cpp), so R = 3.4 m, a 14^3 = 2744-cell box, under the 4096 cap.

No production callers: only cutloose.cpp/.h and its unit tests reference it; #4337 shipped module + tests only, the #215 hooks are later slices.
