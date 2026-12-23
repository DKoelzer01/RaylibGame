---
id: water.test-map-cpu-fluid-timings
title: "Which timings measure the CPU fluid tick: bench step ms, host sections, kernel passes, Run-job stats"
kind: test-map
area: water
topics: [fluids, cpu-tick, benches, perf]
sources: [src/engine/fluid.cpp:RunCpuBench, src/engine/fluidkernel.cpp:PassTimingMs, src/engine/fluidkernel.cpp:RunPass, src/space/main.cpp:main, src/engine/world.cpp, "#3511", "#387"]
paths: [src/engine/fluid.cpp, src/engine/fluidkernel.cpp, src/space/main.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-factcheck-water-3893
status: draft
---
**Bench (`Fluid::RunCpuBench`; `--bench-fluid-cpu` / `--bench-fluid-cpu-lake`, headless, exits before the game).** It turns on `FluidKernel::SetPassTiming` and `gTickTiming`. The scopes differ:
- `CpuBenchResult::ms`: wall ms of one `CpuTick(3)` call.
- Host sections (`kSecNames`: list, pack, begin, substeps, unpack, post, flush): ms per tick inside the non-persistent `CpuTick`. With `gCpuSlots` the bench prints "not measured on the persistent-slot path".
- Kernel passes (`PassTimingMs`: pass0-fall, pass1-plan, pass2-apply, pass3-move): ms per tick in each pass.

**Adding a host section:** `TickMark` has no bounds check. `gTickSecMs` holds `kSecCount` entries and the default (non-fused) `CpuTick` already makes that many marks, so raise `kSecCount` with any new mark.

**Passes:** `FluidKernel::RunPass` fans a pass out over `max(1, min(listed slots, CpuThreads()))` parts, skipping dry cell groups (`g.gon`). `FluidKernel::Substep` runs pass 0, 1, 3, 2; pass 3 only when `p.columns` and `FLUID_COL_QUARTER` is unset.

**Live game:** `Fluid::Stats` carries `classified` / `classifyMs` (last job's classification) and `meshMs` (publish section). `--perf-log` prints a per-second job mix by `JobTag`.

Related: `water.subsystem-cpu-fluid-bench`, `water.recipe-fluid-cpu-tick-rig`.
