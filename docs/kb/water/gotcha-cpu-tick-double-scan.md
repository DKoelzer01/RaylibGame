---
id: water.gotcha-cpu-tick-double-scan
title: "The persistent CPU tick's cpuScanVisits counts two walks: the brick maps are walked once"
kind: gotcha
area: water
topics: [fluids, cpu-tick, perf]
sources: [src/engine/fluid.cpp:CpuTickPersistent, src/engine/fluid.cpp:CpuTick, src/engine/fluid.cpp:cpuBrickWalks, "#4880", "#747"]
paths: [src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 9d9b1628 kbb2-g4
status: draft
---
Trap: `cpuScanVisits` is not a count of walks. In `CpuTickPersistent` (`RAYLIBGAME_CPU_SLOTS`, off by default), pass 1 walks every site's brick map once, setting the skip flags and listing the ready+active bricks, then goes over that list only (#4880). It still adds 2 x the scanned bricks to `cpuScanVisits`, as when there were two walks; `cpuBrickWalks` holds the real touches (scanned + listed), and `cpuScanSleep` the bricks not ready or asleep. The default `CpuTick` counts each brick once.

With `RAYLIBGAME_FLUID_AWAKE_SKIP=1` (default off) and `RAYLIBGAME_CPU_LOD` and `RAYLIBGAME_CPU_FAR` both off, pass 1 is a single loop: `cpuScanVisits` counts only ready+active bricks, once each, and `cpuBrickWalks` is not advanced.
