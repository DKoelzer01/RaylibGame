---
id: water.cpu-tick-skipped-bricks
title: CPU-tick skipped bricks keep their slot, age toward sleep and are woken by face flags
kind: subsystem
area: water
topics: [fluids, cpu-tick, lod, sleep, wake]
sources: [src/engine/fluid.cpp:CpuTickPersistent, src/engine/fluid.cpp:CpuTick, src/engine/fluid.cpp:LodQuiet, src/engine/fluid.cpp:FarSkip, src/engine/fluidkernel.cpp:colPair, src/engine/fluidkernel.cpp:wakesNeighbour, "#3650", "#3651", "#3757"]
paths: [src/engine/fluid.cpp, src/engine/fluidkernel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 af46558e kb-cards
status: draft
---
Two switches skip bricks in the CPU tick: `RAYLIBGAME_CPU_LOD` (#3650, `LodQuiet`: no change, idle >= `kLodIdleMin` = 40, no changed neighbour) and `RAYLIBGAME_CPU_FAR` (#3757, `FarSkip`: bricks beyond `kFarMetres` of the player, GUESS). Counters: `cpuLodSkipped`, `cpuFarSkipped`. The far rule reads `gCpuFocus` (player body id and body-local position), copied on the main thread in `Fluid::Update`; the running guard there means no step job runs at that moment, so the write needs no `simMx`. The job must never read the Scene from the worker.

**What skipping means:**
- A skipped brick stays in `s->bricks` with its slot and packed cells, but is left out of the tick's list and has `g.processed = 0` (persistent path) or `skip[slot] = 1` (old path). It must never be `processed = 1` while out of the list: pass 3 would add a taker delta into a non-list slot and `BeginTick` clears `g.delta` for all slots, losing water.
- The kernel treats `processed = 0` as sleeping: `colPair` plans no flow into it (`sleepNb`) and, where `wakesNeighbour` is true (a spill with surface - bed >= `minSpread`), raises a face wake flag on the processed neighbour. The unpack loop then sets `active = true; idle = 0` on the skipped brick, so it stops being quiet next tick. Skipping is self-healing.
- Its idle still ages (`idle += n` toward `kSleepSteps` = 120); it is not frozen.
- Old-path "ring" slots (packed past the list) are never unpacked: unpack would be an identity, so a skip may do the same. Their faces/carry clear only in the inactive-brick loop.
- `Brick::steady` is GPU-only (never set by the CPU path), so it cannot be a quiet criterion; use changed + idle.

**Not:** do not design a skip that expects idle to stop aging, and do not mark a skipped brick processed.

**Fewer substeps for a brick (#747, `RAYLIBGAME_FLUID_SUBSTEP_LOD`):** a brick that is stepped in only some of a tick's substeps must be `processed = 0` for the substeps it sits out, same as a skipped brick: `readCell` and the face handshake read `processed = 1` as "this brick applies inbound flux this pass", so a busy neighbour would book outflux into it and the mass vanishes. Run one list through every substep (calm bricks in substep 0, then `processed = 0` and a list without them); do not run a second `BeginTick` + `Substep` pass for the calm ones: `g.gcur` (the mask history index) is shared by all slots, so a second pass leaves the first pass's bricks saving their history from the wrong slot, and a second pass leaves the first one's bricks `processed = 1` with a stale `g.b`.
