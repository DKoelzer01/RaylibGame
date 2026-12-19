---
id: water.gotcha-cpu-tick-double-scan
title: The persistent CPU tick scans every brick twice per tick
kind: gotcha
area: water
topics: [fluids, cpu-tick, perf]
sources: [src/engine/fluid.cpp:CpuTickPersistent, src/engine/fluid.cpp:CpuTick, src/engine/fluid.cpp:FarSkip, src/engine/fluid.cpp:LodQuiet, "#747"]
paths: [src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-17 d1cae81e lw23-kb-card-1685
status: draft
---
Pass 1 of `CpuTickPersistent` (the persistent-slot CPU tick) walks every site's brick map twice: a flag loop first (++`cpuFarAge` on ready+active bricks, computes `cpuFarSkip`/`cpuLodSkip`), then the list loop that reads those flags, takes the skip branch and `add()`s each active brick plus running neighbours. The old `CpuTick` path does it in one pass. The full-scan cost per tick is therefore 2x the brick count even when nearly every brick sleeps; a test counting absolute per-tick brick visits must expect the doubling.

Merging the loops is only value-identical with `RAYLIBGAME_CPU_LOD` and `RAYLIBGAME_CPU_FAR` both off: `FarSkip` returns false under `!gCpuFar`, `lod` is gated on `gCpuLod`, so the skip branch never fires; with either on, a brick's flags must be computed before the list loop reads them for a neighbour. Staging has skip counters `cpuLodSkipped`/`cpuFarSkipped` but no scanned-vs-sleep visit counter.
