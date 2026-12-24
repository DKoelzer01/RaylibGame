---
id: water.recipe-fluid-trace-ab
title: "Lockstep trace A/B: checking two fluid code paths are bit-identical"
kind: recipe
area: water
topics: [fluids, lockstep, determinism, tests]
sources: [src/engine/fluid.cpp:RunJob, "#3651", "#4907"]
paths: [src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1d40db8b kb-factcheck-water1-3893
status: draft
---
To show that a refactor or switch (e.g. #3651's persistent CPU slots against the old `CpuTick`) leaves results bit-identical:

1. Run the same scenario twice, switch off then on, both with `RAYLIBGAME_FLUID_LOCKSTEP=1` and `RAYLIBGAME_FLUID_TRACE=1`. Send each run's output to its own `RAYLIBGAME_FLUID_TRACE_FILE`, optionally stopping at `RAYLIBGAME_FLUID_TRACE_STOP`.
2. Each line holds the step count, brick count, fill total and an FNV-1a style 64-bit hash over every brick's **fill bytes only** (bricks sorted by brick coordinates). A difference in flags (which hold the kind), target or shut alone does not show; use step 4 for those.
3. Diff the two files: every line must be equal. (`--scenario-parity` was removed with the GPU sim, #4907.)
4. In one process (unit test): build the identical rig twice on the file-static `sites`, run `CpuTick(3)` N times per rig with the switch off then on, hash fill/flags/target/shut per brick per tick and compare the hash vectors (see water.recipe-fluid-cpu-tick-rig).

If the traces part, localise with `RAYLIBGAME_FLUID_TRACE_BRICKS=1` and `RAYLIBGAME_FLUID_TRACE_CELLS=i,j,k` (see water.cpu-only-fluid-sim and water.switch-fluid-lockstep).

**Not:** do not leave out `RAYLIBGAME_FLUID_LOCKSTEP=1`: without it no tick lines or trace file are written.
