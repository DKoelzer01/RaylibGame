---
id: core.gotcha-gputimer-fluid-segment
title: A cpu:<mark> zone charges the time since the previous mark, so cpu:fluid-read includes UpdatePartSnaps
kind: gotcha
area: core
topics: [perf, profiler, fluid, gpu-timer]
sources: ["src/engine/gputimer.cpp:114", "src/engine/gputimer.cpp:162-165", "src/space/main.cpp:11486", "src/engine/fluid.cpp:2391", "src/engine/fluid.cpp:3463", "src/engine/fluid.cpp:3743", "#1778"]
paths: [src/engine/gputimer.cpp, src/space/main.cpp, src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 2bb2ac99 kb-ui-core-followup-build
status: draft
---
A `cpu:<mark>` profiler zone does not measure one operation: it charges all CPU time since the previous mark to the zone being marked. `CpuMarkOnly` (src/engine/gputimer.cpp:165, called from :114 and :162) does the charging. The frame marks `w-sim-pre` (src/space/main.cpp:11486) before the sim and the fluid system marks `fluid-read` (src/engine/fluid.cpp:2391) after its read; everything in between - including `UpdatePartSnaps` (fluid.cpp:3463, called from `Fluid::Update` at :3743) - lands in `cpu:fluid-read`. Read it as "the segment since w-sim-pre", not "the fluid read alone". The same accounting hides the stalls a mark names: `cpu:game-update` (src/space/main.cpp, the `GpuTimer_CpuMark("game-update")` that ends the per-frame view section) charges everything since the previous mark - the last `step:` mark - so per-system work is not in it: `Animals_Update` lands in `step: animals`, `Fluid::Update` in `step: fluids, waterworks` (#1778). For the GPU side of the timer see lighting.gotcha-gpu-timer-idle.
