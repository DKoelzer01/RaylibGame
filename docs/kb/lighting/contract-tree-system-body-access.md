---
id: lighting.contract-tree-system-body-access
title: TreeSystem gets the body only in update(); onEdits() has no Planetoid
kind: contract
area: lighting
topics: [trees, terrain-edits]
sources: ["src/engine/trees.cpp:TreeSystem::update", "src/engine/trees.cpp:TreeSystem::onEdits", "src/engine/trees.h:kRegrowDelay", "#3256"]
paths: [src/engine/trees.cpp, src/engine/trees.h]
confidence: code-verified
supersedes: []
verified: 2026-12-10 e832bc73 kb-review
status: draft
---
`TreeSystem::update(Planetoid& body, Vector3 camLocal)` (src/engine/trees.cpp) is the only place the body arrives.
`TreeSystem::onEdits(const std::vector<Vector4>& spheres, std::shared_ptr<const TerrainDeltas> snapshot)` has no
`Planetoid&`, so an effect driven by an edit that needs the body must stash the body pointer from `update` in a member.
The system holds `std::shared_ptr<const PlanetField> field` (trees.h). A removed plant regrows as a sapling after
`kRegrowDelay` = 600 s of world time. When a tree is felled the engine reports it through the `gTreeFelled` hook
(trees.h), which the game side sets (`core.contract-engine-game-hooks`).
