---
id: space.contract-treeplant-sync
title: "Planted trees to clients: join snapshot, per-tick changes, resend after a load"
kind: contract
area: space
areas: [space]
topics: [multiplayer, saves, trees, tests]
sources: ["src/engine/treeplants.cpp:TreePlantStore::Clear", "src/space/hostserver.cpp:TreePlantPieces", "src/space/hostserver.cpp:SendTreePlantResync", "#4325"]
paths: [src/engine/treeplants.h, src/engine/treeplants.cpp, src/space/hostserver.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1bfc52a7 kb-triage-set6
status: draft
---
The host sends planted trees in `MsgTreePlants` three ways: the whole set to a joining client (`SendTreePlantsAll`),
each tick's changes (`gTreePlants.changed` -> `SendTreePlantChanges`), and the whole set again with `clear` after a load
or reset (`gTreePlants.cleared` -> `treePlantsResync` -> `SendTreePlantResync`, which drops pending changes).
`Clear()` fires `cleared` even when the store is already empty; the send waits for the next tick, so it sees the loaded set.
`Host_Start` sets both hooks, `Host_Stop` unsets them. A store path that empties plants without `Clear()` leaves clients stale.

Tests: `Net_Send` is not observable in a unit test, so chunking is in the pure `TreePlantPieces(all, clear)`
(at most `kNetTreePlantsMax` per message, `clear` on the first only, an empty snapshot still sends one clearing piece):
`TEST(HostServer, TreePlantPiecesChunkOverTheCap)`.
