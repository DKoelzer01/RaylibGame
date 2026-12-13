---
id: water.gotcha-host-rule-parity-break
title: A CPU = GPU parity break with equal units can be a host rule, not the kernel
kind: gotcha
area: water
topics: [parity, fluids, lockstep]
sources: ["src/engine/fluid.cpp:RunJob", "src/engine/fluid.cpp:takeColFlow", "#3602"]
paths: [src/engine/fluid.cpp]
confidence: session-claim
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
Seen in #3602: fluid/flow parity broke at a traced tick with equal total units and a one-unit hash difference in a vertical brick pair. The twin kernels were not at fault
(divRN matched IEEE division over 80M cases). The host settle rule in `RunJob` ("flowing") read data only the GPU readback fills (winCol sums via `takeColFlow`, the winFlow
change count), so the CPU run settled a brick on another tick. A host rule that reads window state must be fed identically in CpuTick's unpack and the GPU readback, and in lockstep
must not use the GPU change count. Localise with `RAYLIBGAME_FLUID_TRACE_BRICKS=1` on both runs (the number in "fluid trace bricks N:" is the fluid step, not an index), then
`RAYLIBGAME_FLUID_TRACE_CELLS=i,j,k`. MinGW `fmaf` is not a true fma (test with -march=native -mfma); in the sandbox run $GAME from its own cwd. (From a session; unverified.)
