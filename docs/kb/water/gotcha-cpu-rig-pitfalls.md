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
- The dam-break canal/river benches have no source, so the stable-fill census reads ~0% on them. `BenchCanalScene(.., steady = true)` (`--bench-fluid-cpu-canal-steady`, `RunSteadyBench(.., steady)`) walls and lids the channel (solid at z 0 and >= 11, y 0 and 15, end caps), prefills it to 255, and puts a `kSource | kStatic` column at the west end and a `kSource | kStatic | kSink` column (target `kSteadySinkTarget` = 253) at the east end; `massOk` allows 5% drift there. The sink deletes only while its fill is above its target, the source is forced to 255 each substep: a target far below the channel (64) drained 3.4% of the water in the settle and 10.1% in the next 300 ticks, 253 holds it to 0.03% and 0.08% (headless -O1). `RunSteadyBench(.., steady)` first runs `kSteadySettle` (100) ticks, then resets the census (counters, ring, prev table, brick streaks) and starts timing and the mass check, so only the post-settle window counts; it prints the census block itself at the end.
- Never call `CpuSlotTableClear()` between ticks of a persistent-path loop: it zeroes `cpuTickNo` but not each brick's `cpuSlotNeeded`, so from tick 2 on `CpuTickPersistent`'s `add` sees every brick as already added, the list is empty and the scene silently freezes (the empty-list path returns before the census, which then shows 1 ring entry and no changes). Clear only before and after the loop, as `RunSteadyBench` does. Also keep the raw `Site*` before `sites.push_back(std::move(site))`: using the moved-from `unique_ptr` segfaults (code_worker job d079 blamed `CensusCollect` for exactly that).
- Stream rig: upstream cell `kSource` with target = fill; downstream `kSource | kSink`. `kStatic` only affects the ColumnRecord held classification; a still pool is never steady.
- `cpuDirty` (fluid.cpp) gates the persistent-slot repack: a host write into a brick's grid without setting it silently steps the OLD values.
- LOD rigs: a site pushed without `SiteFor` leaves `Site::body = 0`; `SiteFor` matches on exact body and returns nullptr for an unknown one (create=false) - set `rig.sp->body = body.id`. Lightest body to attach: `Planetoid(name, DVec3(0,0,0), EmptyField(radius), radius)` (worldtypes.h).
