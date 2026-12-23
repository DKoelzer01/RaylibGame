---
id: core.subsystem-game-state-globals
title: "Scene holds no player, inventory or survival: they are globals"
kind: subsystem
area: core
topics: [scene, globals, player]
sources: ["src/engine/player.h:player", "src/engine/inventory.h:inventory", "src/space/survival.h:survival", "src/engine/terraintool.h:terrainTool", "src/engine/scene.h:Scene", "src/engine/world.cpp:Planetoid::All", "src/space/main.cpp", "#313"]
paths: [src/engine/scene.h, src/engine/player.h, src/engine/inventory.h, src/space/survival.h]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
`Scene` (src/engine/scene.h) holds objects, `renderOrigin` (a DVec3) and the camera, nothing of the player. Game state is read through globals that reference the
local PlayerSession (#313): `extern Player& player` (player.h), `Inventory& inventory`, `SurvivalState& survival` (src/space/survival.h), `TerrainToolSettings& terrainTool`.
The planet body is found by walking `scene.objects` with `dynamic_cast<Planetoid*>` (objects[0] is the planet; ScenarioCtx does the same); vegetation is `body->trees`
(TreeSystem; `plantsNear(local, range, out)`). Frame helpers on Planetoid: `toLocalD(const DVec3&)` and `toLocalOf(player.position, s.renderOrigin)`.
There is no global `Scene` either: src/space/main.cpp declares `Scene world` as a local. Code that must visit every body without a `Scene` uses
`Planetoid::All()` (src/engine/world.cpp), which returns every live Planetoid (the constructor registers, the destructor erases), including a throwaway one a unit test built.
In a multiplayer host the globals are the local session only; another player's state is not reachable this way.
