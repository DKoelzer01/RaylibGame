---
id: water.recipe-fluid-cpu-tick-rig
title: Driving the CPU fluid tick by hand in a unit test (rig pattern and its traps)
kind: recipe
area: water
topics: [fluids, tests, cpu-tick, unit-tests]
sources: [src/engine/fluid.cpp:CpuTick, src/engine/fluid.cpp:CpuSlotTableClear, src/engine/fluid.cpp:LodQuiet, src/engine/fluid.cpp:cpuEvapTick, src/engine/fluid.cpp:SiteFor, src/engine/fluid.cpp:RunJob, "#3650", "#3651", "#3757", "#472"]
paths: [src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 af46558e kb-cards
status: draft
---
Fluid unit tests live in the `RAYLIBGAME_UNIT_TESTS` block at the end of `src/engine/fluid.cpp`. All `namespace { }` blocks there merge into one anonymous namespace, so tests call `CpuTick`, `PlaceOwed`, the file-static `sites` and switch globals (`gCpuSlots`, `gCpuLod`) directly. `RunJob` is not unit-testable (global `sites`, `WorldJobs()`, GPU and lockstep state): test an extracted helper, as FluidPublish does with `PublishSiteMap`.

**Rig (see the `FluidCpuSlots` and `LodRig` tests):**
1. Build a `Site` with axes {0,0,0}/{1,0,0}/{0,0,1}/{0,1,0}. A site pushed to `sites` without `SiteFor` must set `site->index = (int)sites.size()` first: publish indexes the previous and new snapshot by `Site::index`.
2. Per `Brick`: `::Classify`, fill 255 on non-solid cells, wire `nbr[6]` in order -x +x -y +y -z +z, set `ready = true` (default false; `active` defaults true).
3. Loop `CpuTick(3)` (what a step job runs). `ParallelSlots` works headless.
4. Last statement of the test: reset the switches and call `CpuSlotTableClear()` before the rig pops its site. `cpuOwners` holds raw `Brick*`; a dangling one corrupts a later test (#3769).

**Traps:**
- `cpuEvapTick` is a file-static that persists across calls; evaporation fires every `kEvapEvery` (2400) x `SubstepScale()` substeps. A loop crossing it drifts mass; set `cpuEvapTick = 0` per repeat (the bench driver does) or `RAYLIBGAME_FLUID_NOEVAP=1`.
- Publish clears `Brick::changed` every frame in-game; a hand-driven test must clear it on every brick before each tick, or `LodQuiet` (changed, idle < `kLodIdleMin` = 40, or a changed neighbour) never skips. `Touch` resets idle/changed/steady.
- `Fluid::GetStats().meshMs` is the publish section only (t2 - t1), not the step; `GetStats()` is a non-static member.
- Mass checks are exact: sum the fill bytes and `EXPECT_EQ`.
