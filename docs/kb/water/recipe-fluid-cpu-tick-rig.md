---
id: water.recipe-fluid-cpu-tick-rig
title: Driving the CPU fluid tick by hand in a unit test (rig pattern and its traps)
kind: recipe
area: water
topics: [fluids, tests, cpu-tick, unit-tests]
sources: [src/engine/fluid.cpp:CpuTick, src/engine/fluid.cpp:CpuSlotTableClear, src/engine/fluid.cpp:LodQuiet, src/engine/fluid.cpp:cpuEvapTick, src/engine/fluid.cpp:SiteFor, src/engine/fluid.cpp:RunJob, src/engine/fluid.cpp:RunPublishBench, "#3650", "#3651", "#3757", "#472"]
paths: [src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-factcheck-water-3893
status: draft
---
Fluid unit tests live in the `RAYLIBGAME_UNIT_TESTS` blocks of `src/engine/fluid.cpp`; they can call `CpuTick`, the file-static `sites` and switch globals (`gCpuSlots`, `gCpuLod`) directly. `RunJob()` runs headless too (`Fluid::RunPublishBench` calls it). See also `water.gotcha-cpu-rig-pitfalls`.

**Rig (`FluidCpuSlots`, `LodRig` tests):**
1. Build a `Site`: origin {0,0,0}, e {1,0,0}, n {0,0,1}, u {0,1,0}. When pushing to `sites` without `SiteFor`, set `index = (int)sites.size()` (publish indexes snapshots by it).
2. Per `Brick`: `Classify`, fill 255 on non-solid cells, wire `nbr[6]` (-x +x -y +y -z +z) by hand, set `ready = true` (`active` and `changed` already default true).
3. Loop `CpuTick(3)` (what a step job runs).
4. Before the site is popped: reset the switches and call `CpuSlotTableClear()`, or dangling `Brick*` corrupt a later test (#3769).

**Traps:**
- `cpuEvapTick` persists across calls; evaporation fires every `kEvapEvery` (2400) x `SubstepScale()` substeps. Reset it to 0 (as `RunCpuBench` does each tick) or set `RAYLIBGAME_FLUID_NOEVAP=1`. To force a fire early, seed `kEvapEvery * SubstepScale() - 1`.
- The publish clears `Brick::changed`; a `CpuTick` loop must clear it itself, or `LodQuiet` never skips.
- Ring-trim rig: the candidate needs `active = false`, `ready`, `statSet`, `statKinds = 0`, `statSolid = 0`, `changed = false` (see `FluidRingTrim`).
- Mass checks are exact: sum fill bytes, `EXPECT_EQ`.
- `Fluid::GetStats().meshMs` is the publish section only, not the step.

**Pass timing:** `FluidKernel::SetPassTiming(true)` zeroes and starts the per-pass wall times; `PassTimingMs(double[4])` reads fall, plan, apply, move. Turning it off keeps the values.

**Neighbour wiring:** in the sim `Site::ensure` and `Fluid::Restore` link `nbr` both ways. A hand-built scene that uses
neither must wire `nbr` itself, or `CpuTick` sees isolated bricks: `BenchScene` and `PublishBenchScene` wire the east and
north pairs by hand and set `ready` and `active` themselves.
