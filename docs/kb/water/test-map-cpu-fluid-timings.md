---
id: water.test-map-cpu-fluid-timings
title: Which timings measure the CPU fluid tick: bench step ms, host sections, kernel passes, Run-job stats
kind: test-map
area: water
topics: [fluids, cpu-tick, benches, perf]
sources: [src/engine/fluid.cpp:RunCpuBench, src/engine/fluidkernel.cpp:PassTimingMs, src/engine/fluidkernel.cpp:RunPass, src/space/main.cpp:main, "#3511", "#387"]
paths: [src/engine/fluid.cpp, src/engine/fluidkernel.cpp, src/space/main.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 230d0191 kb-fold-water-945
status: draft
---
Which millisecond number covers what, when attributing CPU fluid tick time:

**Bench (`Fluid::RunCpuBench`, fluid.cpp; headless `--bench-fluid-cpu` / `--bench-fluid-cpu-lake` in main.cpp, exits before the game).** It turns on `FluidKernel::SetPassTiming` and `gTickTiming`; the ms outputs measure different scopes:
- `CpuBenchResult::ms` - wall ms of one `CpuTick(3)` call: a whole tick on the old CPU path.
- Host sections (`gTickSecMs`, `kSecNames`: list, pack, begin, substeps, unpack, post, flush) - ms per tick inside `CpuTick`; on the persistent-slot path (`gCpuSlots`) RunCpuBench prints a "not measured on the persistent-slot path" line before the section rows.
- Kernel passes (`gPassMs[4]` via `FluidKernel::PassTimingMs`, fluidkernel.cpp; names pass0-fall, pass1-plan, pass2-apply, pass3-move) - ms per pass inside the substeps.

`RunCpuBench` calls `CpuTick` on the main thread with an idle pool, so it measures fluid's own scaling (Amdahl + dispatch), not pool contention - compare it against a `--bench-fly` run to separate the two.

**Reading an A/B:** `FluidKernel::RunPass` fans each pass out over `max(1, min(cells, CpuThreads()))` parts (`ParallelParts`, jobsystem.h) across one slot list with one wet-group mask (`g.gon`, dry cells skipped), so a switch that changes a pass's per-cell work moves only that pass's ms; a switch that changes which cells are active (wake/sleep, `p.columns`) moves all four passes at once. `FluidKernel::Substep` runs pass 0, 1 and 2, plus pass 3 only when `p.columns` and `FLUID_COL_QUARTER` is unset.

**Live game.** `RunJob` records `jobClassified` / `jobClassifyMs` (classification wall ms, #3511) and the publish section's `meshMs`; the per-second job mix is `--perf-log` (#387; the JobTag counters `queuedOf`/`submittedOf`/`doneOf` in jobsystem.h, `core.job-system`).

Related: `water.subsystem-cpu-fluid-bench` (harness and flags), `water.recipe-fluid-cpu-tick-rig` (pass timing in a unit test).
