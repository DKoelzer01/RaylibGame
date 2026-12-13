---
id: water.gotcha-cpu-rig-pitfalls
title: CPU fluid rig pitfalls: single-brick sites, walled channels, slot routing
kind: gotcha
area: water
topics: [fluids, tests, cpu-tick, unit-tests]
sources: [src/engine/fluid.cpp:LevelSite, src/engine/fluid.cpp:cpuDirty, src/engine/fluid.cpp:CpuTickPersistent, src/engine/fluidkernel.cpp:colPair, "#674", "#3769", "#855"]
paths: [src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 59939ba6 kb-cards-water-terrain-3893b
status: draft
---
Companion to `water.recipe-fluid-cpu-tick-rig` (the rig pattern itself).

- Single-brick headless rig: set `gCpuSlots = false`, `gCpuLod = false`, `cpuEvapTick = 0`; build the `Site` with axes origin {0,0,0}, e {1,0,0}, n {0,0,1}, u {0,1,0} and `index = (int)sites.size()`; write the brick's flags/fill/target directly (no `Classify` needed); `ready = true` (`active` defaults true). Keep `Brick* bs = up.get()` BEFORE the `std::move` into `s.bricks[Key(0,0,0)]`: the Brick keeps its address after the Site move (precedent: the FluidStateHash rig). Drive with a `RunJob()` loop - a few hundred calls span several settle windows (`kSettleSteps`). Cleanup: `gCpuSlots = false`, `CpuSlotTableClear()`, `sites.pop_back()`. Assert `bs->steady` directly.
- A single-brick site is never levelled: `LevelSite` skips a group with at most one leaf (`minLeaves` in fluid.cpp). The rig must write every flag itself: a source cell gives only into `kDug` cells.
- `CpuTick` starts with the persistent-slot routing (`if (gCpuSlots) { CpuTickPersistent(n); return; }`); `cpuSlot` is assigned in the scan and reset to -1 each tick. Its brick gate is `ready && active` - the steady block runs for every ready brick.
- A channel that must carry a net current has to be walled (two cells of `kSolid` above and below) and lidded, or it floods and dilutes (working rig, #674): a `kDug` trench, `kSolid` walls, a `kSource | kStatic` head, and a `kSource | kStatic | kSink` tail whose target is below its fill.
- Stream rig: upstream cell `kSource` with target = fill; downstream `kSource | kSink`. `kStatic` only affects the ColumnRecord held classification; a still pool is never steady.
- `cpuDirty` (fluid.cpp) gates the persistent-slot repack: a host write into a brick's grid without setting it silently steps the OLD values.
- LOD rigs: a site pushed without `SiteFor` leaves `Site::body = 0`; `SiteFor` matches on exact body and returns nullptr for an unknown one (create=false) - set `rig.sp->body = body.id`. Lightest body to attach: `Planetoid(name, DVec3(0,0,0), EmptyField(radius), radius)` (worldtypes.h).
- Persistent-slot rigs: call `CpuSlotTableClear()` while the rig is still alive (before its scope ends). The table holds raw `Brick*`; clearing after the rig is destroyed writes `cpuSlot = -1` into freed memory, a heap corruption that crashes a later test only some runs (#747).
