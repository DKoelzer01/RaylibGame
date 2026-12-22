---
id: space.gotcha-loadline-bodies-exist
title: "Bodies and netIds already exist when extras load lines run"
kind: gotcha
area: space
topics: [saves, bodies]
sources: ["src/engine/world.cpp", "src/space/gamesave.cpp:GameSave_Register", "src/engine/treeplants.cpp:TreePlants_LoadLine"]
paths: [src/engine/world.cpp, src/engine/treeplants.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-factcheck
status: draft
---
`regenerateWorld` runs before `loadExtrasHook`, so bodies and their netIds exist when the extras lines load. A `LoadLine`
may resolve a body name to its netId at once (as `TreePlants_LoadLine` does); it need not wait for `loadDoneHook`.
The save contract: `space.contract-saves`.
