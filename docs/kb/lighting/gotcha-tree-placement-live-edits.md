---
id: lighting.gotcha-tree-placement-live-edits
title: "Tree placement reads the live world: edits can uncover plants (#3256)"
kind: gotcha
area: lighting
topics: [trees, terrain, edits]
sources: [src/engine/trees.cpp:TreeSystem::onEdits, src/engine/trees.cpp:Trees_CountScatter, "#3256"]
paths: [src/engine/trees.cpp, src/engine/voxel.cpp, src/engine/world.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
`BuildTile` (trees.cpp) runs its density probes (solid/dens, buried, underfoot, cramped) on the generated density PLUS the delta lattice. Every terrain edit re-requests nearby tiles (`TreeSystem::onEdits`, called from world.cpp `AfterTerrainEdits`). So a candidate the generated world rejected (under a density boulder's overhang or a tor lip, `voxel.cpp:rockFeature`) appears when the player mines the rock, and digging or filling can add or move plants. `Trees_CountScatter` is the delta-free build. Scatter stones (instances, incl. the boulder class) never block trees: one plant per 4 m cell. Fix options: `Z:\claude-media\notes\terrain\2026-12-08-3256-tree-boulder-popin.md`.
