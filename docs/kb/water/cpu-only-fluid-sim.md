---
id: water.cpu-only-fluid-sim
title: "The fluid sim is CPU only: one kernel, no GPU twin to keep in step"
kind: invariant
area: water
topics: [fluids, cpu, determinism, multiplayer, headless]
sources: [src/engine/fluidkernel.h, src/engine/fluidkernel.cpp:FluidKernel::Substep, src/engine/fluid.cpp:CpuTick, src/engine/fluid.cpp:FlushEnsures, src/engine/fluid.cpp:SiteGRoot, "docs/notes/decisions.md Water: CPU only, lockstep in multiplayer (12-12)", "docs/notes/decisions.md Water: the GPU sim path is deleted (12-19/20)", "#4907", "#4925", "#4921", "#968"]
paths: [src/engine/fluidkernel.h, src/engine/fluidkernel.cpp, src/engine/fluid.cpp]
confidence: doc-derived
supersedes: [water.cpu-gpu-parity, water.gpu-step-invariants, water.gotcha-gpu-mirror-lag, water.test-map-gpu-fluid-scenarios, water.gotcha-host-rule-parity-break]
verified: 2026-12-22 1d40db8b kb-factcheck-water1-3893
status: draft
---
The water step has ONE kernel, the cell passes in `src/engine/fluidkernel.cpp`, run by `CpuTick` through
`FluidKernel::Substep` (or `TickFused` with `RAYLIBGAME_FLUID_ONEFANOUT=1`, the same `Pass::cell`). The GPU twin
(`fluid_step.comp`, `fluid_delta.comp`, the pack/flowpack/groups shaders, `half_rn.glsl`) is deleted (user rulings 12-12
and 12-19, #4907; code removal in PR #4925). Nothing keeps a second implementation in step: a kernel change is one file,
and the "two kernels must agree" rules, `divRN`/`packHalfRN` rounding twins, `GpuDelta` mirror deltas and
`--scenario-parity` (CPU against GPU) no longer exist. The old cards (`water.cpu-gpu-parity`,
`water.gpu-step-invariants`, `water.gotcha-gpu-mirror-lag`, `water.test-map-gpu-fluid-scenarios`) are superseded by
this one; #968 (CPU and GPU diverge on a released reach) lost its meaning with the GPU path.

**Why it matters.** Water is optimised for the CPU so a headless server can run it, and lockstep multiplayer needs
every machine to compute the same cells (`water.switch-fluid-lockstep`, `water.contract-state-hash-lockstep`). Do not
open parity work against a GPU sim, and do not add a compute-shader path for fluid without a new user ruling.

**What stays.**
- The CPU flow-readout twin and the host flowing rule (`winTicks > 0`): the test for flowing starts from ticks published
  (then narrowed by the net current), not from a change count only a GPU readback could fill. A host rule that reads
  window state must see the same data on every machine.
- The steady-brick lockstep rule (`water.invariant-cpu-settle-net-current`).
- `gpucompute` / `glcaps` (terrain generation and other users), GPU water DRAWING (the surface, `water.water-mesh`), GPU
  terrain generation. The water-heightfield upload (`water.switch-water-hf`) stays off on a server (ruled; the switch is
  off by default).
- Fixed brick creation order (`FlushEnsures`) and shared floats computed once on the host (`SiteGRoot`): they keep runs
  repeatable, not CPU = GPU.
- Kernel rules unchanged: only processed bricks exchange water; writes that can cross slots (column-move deltas, flow
  readout, a neighbour's wake flag) and shared limiter state use integer atomics or ordered merges so thread order never
  changes the result; an empty cell that gets fluid takes
  the giver's kind (`water.kinds-never-mix`); a cell never exceeds 255 minus its ground share
  (`FluidKernel.CellsNeverOverfill`, `.DamBreakConservesWaterExactly`, `.IsDeterministic`).

**Server and client (user, 12-20).** IPBF particles stay client-only (option 3, `water.decision-water-model` and the
12-17 entry). Until S0 (#4176) replaces the legacy model, a headless server keeps running today's legacy CPU water sim;
it switches to S0 only once S0 ships. The server has no GPU or render path for water.

**Tests.** The CPU twins (`fluid/dam-break-cpu`, `fluid/u-bend-cpu`, `fluid/mass-ledger-cpu`) and hosted null-GL
shards exercise the only kernel. The scenario flag `needsGpuFluid` and `RAYLIBGAME_SCENARIO_GPU_FLUID=skip` (set in
selfhosted.yml) still exist: with `skip`, tag and `all` selections leave the flagged scenarios out
(`tools-and-ci.gotcha-gpu-fluid-step-leftovers`).

`FLUID_CPU` is no longer read by the source.
