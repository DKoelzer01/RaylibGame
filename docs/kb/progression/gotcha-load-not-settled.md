---
id: progression.gotcha-load-not-settled
title: Factory state is not settled right after LoadWorldSave
kind: gotcha
area: progression
topics: [factory, saves, scenarios]
sources: [src/engine/world.cpp:LoadWorldSave, src/engine/factory.cpp:Factory::Load, "#3699"]
paths: [src/engine/world.cpp, src/engine/factory.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 37dbf6d2b kb-progression1-factcheck
status: draft
---
**Symptom.** A scenario compares `Factory::StateHash()`/`RegionHashes()` or reads machine contents right after
`LoadWorldSave` and sees the pre-load sim.

**Cause.** `LoadWorldSave` (`src/engine/world.cpp`) calls `Factory::Load(f, bodyId)`, which does not apply the machine rows.
They wait in `pendingStates`/`pendingBelts` (`src/engine/factory.cpp`) until the plot's layout reaches the sim (see
`progression.contract-saves`). `Factory::Reset()` runs when the old bodies unload (also `world.cpp`), so for a moment the
sim still holds the old state or nothing.

**What to do.** Run `Factory::Sync(world)` and `Factory::WaitTicks(n)` on later frames before comparing hashes or reading
items. Found while designing the #3699 region-checksum reload scenario.
