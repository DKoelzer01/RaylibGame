---
id: water.test-map-cpu-fluid-timings
title: Which timings measure the CPU fluid tick: bench step ms, host sections, kernel passes, Run-job stats
kind: test-map
area: water
topics: [fluids, cpu-tick, benches, perf]
sources: [src/engine/fluid.cpp:RunCpuBench, src/engine/fluidkernel.cpp:PassTimingMs, src/space/main.cpp:main, "#3511", "#387"]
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

**Live game.** `RunJob` records `jobClassified` / `jobClassifyMs` (classification wall ms, #3511) and the publish section's `meshMs`; the per-second job mix is `--perf-log` (#387; the JobTag counters `queuedOf`/`submittedOf`/`doneOf` in jobsystem.h, `core.job-system`).

Related: `water.subsystem-cpu-fluid-bench` (harness and flags), `water.recipe-fluid-cpu-tick-rig` (pass timing in a unit test).
