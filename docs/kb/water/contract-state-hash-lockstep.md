---
id: water.contract-state-hash-lockstep
title: Fluid::StateHash: the water lockstep comparison primitive, and what it does not cover
kind: contract
area: water
topics: [fluids, lockstep, determinism]
sources: [src/engine/fluid.cpp:Fluid::StateHash, src/engine/factory.cpp:Factory::StateHash, src/space/scenario.cpp:WaterHash, "#333"]
paths: [src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 59939ba6 kb-cards-water-terrain-3893b
status: draft
---
`Fluid::StateHash()` (fluid.cpp) is the lockstep comparison primitive (#333, step 1): FNV-1a 64, same basis and prime
as `Factory::StateHash` (factory.cpp), over the file-static `sites` sorted by (body, index) and each `Site::bricks`
map sorted by key - independent of iteration order and worker count. Hash only: no behaviour change. Clients compare
at their lockstep grid tick; a mismatch triggers the snapshot resync (`Fluid::Save`/`Load` + re-anchor between ticks).
Unit rigs: the FluidStateHash family in fluid.cpp's unit-test block. Design:
docs/notes/lockstep-simclock-farskip.md.

Coverage vs slots: it hashes water state, not worker placement. The comment above `Fluid::StateHash` lists what is NOT
hashed: GPU pool slots, draw/publish state, stats, levelling marks, soil, column records. Persistent CPU slot
assignment (`cpuSlot`) is scratch the same way: identical water in different slot layouts hashes equal.

Tick numbering: the lockstep tick is `floor((SimTime() - gLockstepOrigin) / kTickSeconds)` (fluid.cpp) - dropped sim
steps only delay ticks, never skip one; dropped time is never recovered. The play-mode catch-up (`TicksDue`) is
frame-phase dependent: never use it for multiplayer. The river release refresh cadence (`UpdateRiverFlow`, #4177)
counts sim steps (20*kSubsteps = 1 s of sim), not wall seconds: the cadence depends only on stepCount, so lockstep
peers that have stepped the same number of times fire the releases on the same tick.

Not the scenario hash: `determinism_state_hash` hashes WaterField snapshots via `WaterHash` (scenario.cpp;
`water.invariant-waterhash-sorted`). Do not touch golden_hashes.txt for a Fluid-side hash change.
