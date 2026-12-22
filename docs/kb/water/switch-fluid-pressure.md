---
id: water.switch-fluid-pressure
title: "RAYLIBGAME_FLUID_PRESSURE: the U-bend pressure pass, default on"
kind: switch
area: water
topics: [fluids, env, pressure]
sources: [src/engine/fluidkernel.h:FluidKernel::Params, src/engine/fluid.cpp:PressureOn, "docs/notes/architecture.md Fluids", "#1168", "#1898", tools/ci/known_failures.txt]
paths: [src/engine/fluidkernel.h, src/engine/fluidkernel.cpp, src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1d40db8b kb-factcheck-water1-3893
status: reviewed
---
`RAYLIBGAME_FLUID_PRESSURE`, `EnvFlagOr(..., true)`: **on by default** since #1898 (the user chose "Option A pressure
pass"). Full cells carry the head of the free surface they connect to, so water climbs the far leg of a U-bend and a
flooded cave rises to its feed level. CPU only (the GPU kernel was removed, #4907); heads are kept per brick between
ticks (`Brick::press`) on the default path; with `RAYLIBGAME_CPU_SLOTS` they stay in the slot grid until the slot is
released.

`=0` turns it off. `fluid/u-bend-off` and `fluid/u-bend-off-cpu` run that way as baselines and **fail by design** (the
pits stand ~1.77 m apart, want under 0.15 m): they are in `tools/ci/known_failures.txt`, do not "fix" them.

`PressureOn()` reads the value on first use, not at static init, because a scenario's `s.env` is set in `main()`.

Not done: true compression (over-full cells) waits for a 16-bit fill (#642).
