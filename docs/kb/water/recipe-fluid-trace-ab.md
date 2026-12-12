---
id: water.recipe-fluid-trace-ab
title: Lockstep trace A/B: proving two fluid code paths bit-identical
kind: recipe
area: water
topics: [fluids, lockstep, determinism, tests]
sources: [src/engine/fluid.cpp:RunJob, src/space/scenario.cpp, "#3651"]
paths: [src/engine/fluid.cpp, src/space/scenario.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 af46558e kb-cards
status: draft
---
To show that a refactor or switch (e.g. #3651's persistent CPU slots against the old `CpuTick`) leaves results bit-identical:

1. Run the same scenario twice, switch off then on, both with `RAYLIBGAME_FLUID_LOCKSTEP=1` and `RAYLIBGAME_FLUID_TRACE=1`. Send each run's output to its own `RAYLIBGAME_FLUID_TRACE_FILE`, optionally stopping at `RAYLIBGAME_FLUID_TRACE_STOP`.
2. The trace hashes each tick's bricks with FNV-1a 64 (bricks sorted by key) plus the fill total.
3. Diff the two files: every line must be equal. The `--scenario-parity` harness in `src/space/scenario.cpp` shows the compare pattern.
4. In one process (unit test): build the identical rig twice on the file-static `sites`, run `CpuTick(3)` N times per rig with the switch off then on, hash fill/flags/target/shut per brick per tick and compare the hash vectors (see water.recipe-fluid-cpu-tick-rig).

If the traces part, localise with `RAYLIBGAME_FLUID_TRACE_BRICKS=1` and `RAYLIBGAME_FLUID_TRACE_CELLS=i,j,k` (see water.gotcha-host-rule-parity-break and water.switch-fluid-lockstep).

**Not:** do not compare unlocked runs; without lockstep the step count per frame differs and the hashes part for timing reasons.
