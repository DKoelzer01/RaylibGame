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
verified: 2026-12-13 59939ba6 kb-cards-water-terrain-3893b
status: draft
---
Fluid unit tests live in the `RAYLIBGAME_UNIT_TESTS` block at the end of `src/engine/fluid.cpp`. All `namespace { }` blocks there merge into one anonymous namespace, so tests call `CpuTick`, `PlaceOwed`, the file-static `sites` and switch globals (`gCpuSlots`, `gCpuLod`) directly. `RunJob()` IS headless-callable once the rig's bricks are ready - `Fluid::RunPublishBench` calls it directly (precedent); `stepCount` advances 1-2 per call, so a few hundred calls span the settle windows. Rig variants and slot-routing traps: `water.gotcha-cpu-rig-pitfalls`.

**Rig (see the `FluidCpuSlots` and `LodRig` tests):**
1. Build a `Site` with axes {0,0,0}/{1,0,0}/{0,0,1}/{0,1,0}. A site pushed to `sites` without `SiteFor` must set `site->index = (int)sites.size()` first: publish indexes the previous and new snapshot by `Site::index`.
2. Per `Brick`: `::Classify`, fill 255 on non-solid cells, wire `nbr[6]` in order -x +x -y +y -z +z, set `ready = true` (default false; `active` and `changed` both default true - `Brick` field initialisers).
3. Loop `CpuTick(3)` (what a step job runs). `ParallelSlots` works headless.
4. Last statement of the test: reset the switches and call `CpuSlotTableClear()` before the rig pops its site. `cpuOwners` holds raw `Brick*`; a dangling one corrupts a later test (#3769).

**Traps:**
- `cpuEvapTick` is a file-static that persists across calls; evaporation fires every `kEvapEvery` (2400) x `SubstepScale()` substeps. A loop crossing it drifts mass; set `cpuEvapTick = 0` per repeat (the bench driver does) or `RAYLIBGAME_FLUID_NOEVAP=1`.
- Publish clears `Brick::changed` every frame in-game; a hand-driven test must clear it on every brick before each tick, or `LodQuiet` (changed, idle < `kLodIdleMin` = 40, or a changed neighbour) never skips. `Touch` resets idle/changed/steady.
- `Fluid::GetStats().meshMs` is the publish section only (t2 - t1), not the step; `GetStats()` is a non-static member.
- Mass checks are exact: sum the fill bytes and `EXPECT_EQ`.
- A ring-trim A/B rig must make the candidate quiet on both axes: `active = false` AND `changed = false` (pass 1 skips inactive; `RingTrimSkip` needs `!changed`), `ready` stays true - see the `FluidRingTrim` rig in fluid.cpp.

**Pass timing:** `FluidKernel::SetPassTiming(bool)` / `FluidKernel::PassTimingMs(double out[4])` give per-pass wall time (`gPassMs[4]`; names `kPassNames` in fluid.cpp: fall, plan, apply, move); `RunCpuBench` turns it on beside `gTickTiming`. `SetPassTiming(false)` does not zero the accumulators - only `true` does - so a read after turning it off keeps the last run's values. A per-position clock accumulator (indexed by list position, written inside a kernel run lambda) needs no atomics: the kernel's run lambdas stride `for (int i = part; i < n; i += parts)`, so every position has exactly one owning part; gate clock reads on the accumulator being non-empty.

Multi-brick hand-built scenes: neighbour wiring is not free. In the sim, Site::ensure and Fluid::Restore (fluid.cpp) write Brick::nbr[6] in both directions (offsets d[6][3] = -x +x -y +y -z +z; sets b->nbr[f] and the neighbour's nbr[f ^ 1]). A hand-built scene (flags/fill direct, no Classify, no ensure) must wire nbr itself or CpuTick sees isolated bricks: BenchScene and PublishBenchScene wire the east and north pairs by hand (nbr[1]/nbr[0], nbr[3]/nbr[2]) and set ready and active themselves.
