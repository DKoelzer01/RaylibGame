---
id: water.cpu-tick-skipped-bricks
title: CPU-tick skipped bricks keep their slot, age toward sleep and are woken by face flags
kind: subsystem
area: water
topics: [fluids, cpu-tick, lod, sleep, wake]
sources: [src/engine/fluid.cpp:CpuTickPersistent, src/engine/fluid.cpp:CpuTick, src/engine/fluid.cpp:LodQuiet, src/engine/fluid.cpp:FarSkip, src/engine/fluid.cpp:Fluid::SetFocusSource, src/engine/fluidkernel.cpp:colPair, src/engine/fluidkernel.cpp:wakesNeighbour, "#3650", "#3651", "#3757"]
paths: [src/engine/fluid.cpp, src/engine/fluidkernel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 kbpilot fact-check
status: draft
---
Two switches skip bricks in the CPU tick: `RAYLIBGAME_CPU_LOD` (#3650, `LodQuiet`: no change, idle >= `kLodIdleMin` = 40, no changed neighbour) and `RAYLIBGAME_CPU_FAR` (#3757, `FarSkip`: on a body with a focus, an unchanged brick with no changed neighbour and nothing to displace, over `kFarMetres` = 96 m (GUESS) from every focus on that body). Counters: `cpuLodSkipped`, `cpuFarSkipped`. The far rule reads `gCpuFoci` (body id and body-local position per focus), filled on the main thread in `Fluid::Update` from `localFocus` and the `Fluid::SetFocusSource` callback (the host gives every player, #3924; lockstep reads only the callback, quantised when the skips are shared); the running guard there means no step job runs at that moment, so the write needs no `simMx`. The job must never read the Scene from the worker.

**Gating:** both are env flags, off by default (`gCpuLod`, `gCpuFar`); in lockstep they stay as set unless `RAYLIBGAME_LOCKSTEP_SHARED_SKIPS` is off, when `LockstepForceSkips` forces both off (see `water.gotcha-cpu-focus-lockstep`). In `CpuTick` the quiet check runs first: `cpuFarSkip` needs `!quiet && cpuFarAge % 4 != 0 && FarSkip`, so a far brick still steps every fourth far-age tick; the skip counters are exclusive branches. `CpuTickPersistent`'s quiet guard also needs `gCpuLod`.

**What skipping means:**
- A skipped brick stays in `s->bricks` with its slot and packed cells, but is left out of the tick's list and has `g.processed = 0` (persistent path) or `skip[slot] = 1` (old path). It must never be `processed = 1` while out of the list: pass 3 would add a taker delta into a non-list slot and `BeginTick` clears `g.delta` for all slots, losing water.
- The kernel treats `processed = 0` as sleeping: `colPair` plans no flow into it (`sleepNb`) and, where `wakesNeighbour` is true (a spill at least `minSpread` deep, or A's run and the neighbour's column (wet, or a dry floor) with surfaces `wakeUnits` or more apart above the higher bed and `minSpread` of depth over that bed), raises a face wake flag in the processed brick's slot. The unpack loop then sets `active = true; idle = 0` on the skipped brick, so it stops being quiet next tick. Skipping is self-healing.
- Its idle still ages (`idle += n` toward `kSleepSteps` = 120); it is not frozen.
- Old-path "ring" slots (packed past the list) are never unpacked: unpack would be an identity, so a skip may do the same. The inactive-brick faces/carry clear covers only the slots before them (listed and skipped).
- `Brick::steady` cannot be a quiet criterion: since #674 the publish path sets it on CPU water (never in lockstep) (`water.invariant-cpu-settle-net-current`), and `steady` does not keep a brick awake: the idle count and flat sleep do not check it. Use changed + idle.

**Not:** do not design a skip that expects idle to stop aging, and do not mark a skipped brick processed.
