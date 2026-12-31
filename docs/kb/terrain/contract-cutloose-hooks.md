---
id: terrain.contract-cutloose-hooks
title: "Cut-loose (#215): where a caller hooks in, and what does not exist"
kind: contract
area: terrain
topics: [terrain-edit, multiplayer, physics]
sources: [src/engine/terraintool.cpp:CheckOreVein, src/space/hostserver.cpp:OnEditRequest, src/engine/world.cpp:AfterTerrainEdits, src/space/netclient.cpp, src/engine/particles.cpp, "#215"]
paths: [src/engine/terraintool.cpp, src/space/hostserver.cpp, src/engine/world.cpp, src/space/netclient.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-review-3893
status: draft
---
Design anchors for calling `CutLoose_AfterCarve` (`terrain.contract-cutloose`), which has no production caller yet.

- Hook after the player's carve: `terraintool.cpp` (`ApplyTerrainEdit` with `EditCause::Player`, then
  `CheckOreVein`) and, for joined players, `hostserver.cpp:OnEditRequest` (`TerrainTool_DigYield`,
  `ApplyTerrainEdit`, `SendToJoined`, `SendInventoryDeltas`). Not inside `ApplyTerrainEdits`/`AfterTerrainEdits`:
  cut-loose carves re-enter them and every `EditCause` shares them.
- Multiplayer: derive on the server only and send each carve as an ordinary `MsgTerrainEdit`; a client applies it
  as `EditCause::Remote` and runs no pass of its own.
- No falling debris exists to build on: `ParticleKind::Debris` is a visual billboard that bounces at a fixed radius,
  not off terrain. `CheckOreVein` is the precedent for carving leftover rock and crediting items.
