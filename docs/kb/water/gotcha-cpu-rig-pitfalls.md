---
id: water.gotcha-cpu-rig-pitfalls
title: "CPU fluid rig pitfalls: single-brick sites, walled channels, slot routing"
kind: recipe
area: water
topics: [fluids, tests, cpu-tick, unit-tests]
sources: [src/engine/fluid.cpp:CpuTick, src/engine/fluid.cpp:CpuTickPersistent, src/engine/fluid.cpp:CpuSlotTableClear, src/engine/fluid.cpp:BenchCanalScene, src/engine/fluid.cpp:RunSteadyBench, src/engine/fluid.cpp:SiteFor, src/engine/fluid.cpp:FlushEnsures, "#674", "#747"]
paths: [src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kbw-factcheck
status: draft
---
CPU fluid rig variants and traps; the rig pattern itself is `water.recipe-fluid-cpu-tick-rig`.

**Single-brick headless rig** (precedent: test `FluidCpuSteady.ChannelFlowTurnsSteadyAndClears`): `gCpuSlots = false`, `gCpuLod = false`, `cpuEvapTick = 0`; `Site` axes origin {0,0,0}, e {1,0,0}, n {0,0,1}, u {0,1,0}, `index = (int)sites.size()`; write flags / fill / target directly (no `Classify`); set `ready = true`. Keep `Brick* bs = up.get()` before moving the brick into the site. Drive with `RunJob()`; clean up with `gCpuSlots = false; CpuSlotTableClear(); sites.pop_back();`.

**Current through a channel** (same test): a walled, lidded `kDug` trench, a `kSource | kStatic` head, a `kSource | kStatic | kSink` tail with a low target. A brick with a net current turns `steady`; one at rest sleeps (#674). A source gives only into `kDug` cells.

**Steady bench** `--bench-fluid-cpu-canal-steady` (`BenchCanalScene(.., steady)`): walled channel, sink target `kSteadySinkTarget` = 253 (a target of 64 drained 3.4% of the water in the settle and 10.1% in the next 300 ticks). `RunSteadyBench` settles `kSteadySettle` = 100 ticks, resets the census, then times; `massOk` allows 5% drift.

**Traps**
- `CpuTick` routes to `CpuTickPersistent` when `gCpuSlots` is set.
- Never call `CpuSlotTableClear()` between ticks of a persistent-path loop: it zeroes `cpuTickNo` but not `Brick::cpuSlotNeeded`, so from the second tick `add` skips every brick and the scene silently freezes.
- A host write into a brick's grid must set `cpuDirty`, or the persistent path steps the old values.
- LOD rigs: a site pushed without `SiteFor` has `body = 0`, and `SiteFor` matches the body exactly. Set `body = body.id`; a light body is `Planetoid(name, DVec3(0,0,0), std::make_shared<EmptyField>(r), r)`.
- A wet multi-brick rig can grow bricks mid-run (`ensureQueue`, `FlushEnsures`). Do not assert absolute scan counts; compare A against B, or keep water off outer faces.
