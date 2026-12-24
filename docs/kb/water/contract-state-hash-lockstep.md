---
id: water.contract-state-hash-lockstep
title: "Fluid::StateHash: the water lockstep comparison primitive, and what it does not cover"
kind: contract
area: water
topics: [fluids, lockstep, determinism]
sources: [src/engine/fluid.cpp:Fluid::StateHash, src/engine/factory.cpp:Factory::StateHash, src/space/scenario.cpp:WaterHash, "#333", src/engine/fluid.cpp:Fluid::Capture, src/engine/fluid.cpp:Fluid::Restore, "docs/notes/water-lockstep-netcode-plan.md"]
paths: [src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-factcheck-water-3893
status: draft
---
`Fluid::StateHash()` (fluid.cpp) is the lockstep comparison primitive (#333): FNV-1a 64, same basis and prime as `Factory::StateHash`. Each brick is hashed, then folded per site in key order, then sites in (body, index) order, so map order and worker count do not matter. `Fluid::NoteStamp(tick, hostHash)` compares at exactly that tick. The `FluidStamp` message is defined in netproto.h; nothing in `src/space` sends it.

**Not covered** (comment above `StateHash`): GPU pool slots, draw/publish state, stats, levelling marks, soil, column records, springs and releases. `cpuSlot` is not hashed either. `stepCount` is not hashed, but `Brick::flatSince` and `checkStep` are absolute step counts that are.

**Resync:** `Fluid::Capture(bodyId)` / `Fluid::Restore(snap)` (in memory, one body; carries `stepCount`; Capture asserts no pending or owed bricks). Nothing outside fluid.cpp calls them yet. TEST `FluidSnapshot.RoundTripRestoresStateHash`. `Save`/`Load` is not a resync path: Load restores only fill and kind bits of the saved bricks.

**Ticks:** with `RAYLIBGAME_FLUID_LOCKSTEP`, `Fluid::Update` takes its tick from `floor((SimTime() - gLockstepOrigin) / kTickSeconds)`. Never use the play-mode catch-up (`TicksDue`, frame time) for multiplayer. `UpdateRiverFlow`'s refresh cadence counts sim steps (20 x `kSubsteps`), not wall seconds.

**Not the scenario hash:** `determinism/state-hash` hashes water through `WaterHash` (scenario.cpp; `water.invariant-waterhash-sorted`). Design: docs/notes/water-lockstep-netcode-plan.md.
