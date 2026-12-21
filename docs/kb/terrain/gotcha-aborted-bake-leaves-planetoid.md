---
id: terrain.gotcha-aborted-bake-leaves-planetoid
title: An aborted erosion bake still leaves the half-built planetoid in world.objects
kind: gotcha
area: terrain
topics: [bake, world-load, cancel]
sources: ["src/engine/world.cpp:generateWorld", "src/engine/world.cpp:unloadWorld", "src/engine/erosion.h:PlanetErosion_RequestAbort", "#2964"]
paths: [src/engine/world.cpp, src/space/main.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
`generateWorld` spawns the bake thread, waits in `while (!baked.load())` (calling `gWorldGenWait`), and after the join pushes
the planetoid into `world.objects` unconditionally, even when `PlanetErosion_RequestAbort()` made the build return early
(an aborted bake writes no erosion cache). After a confirmed Cancel on the "Shaping the world" screen the Scene can still hold
the aborted body until something unloads it. PR #2964's cancel branch in main.cpp sets gameState = 0 and worldFresh = false but
(as read 2026-12-05) does not call `unloadWorld`, so a scenario check `c.body == nullptr` after cancel depends on that;
re-read the branch before writing it. `regenerateWorld` = `unloadWorld` + `generateWorld`, so the next New World starts
clean either way. See ui-ux.contract-loadcancel-counters for driving the cancel.
