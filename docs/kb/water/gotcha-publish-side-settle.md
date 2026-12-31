---
id: water.gotcha-publish-side-settle
title: Publish-side settle and flat sleep keep judging bricks the CPU tick skips
kind: gotcha
area: water
topics: [fluids, sleep, settle, cpu-tick, skip]
sources: [src/engine/fluid.cpp:publishBrick, src/engine/fluid.cpp:FlatSleepDue, src/engine/fluid.cpp:Touch, "#2762", "#366", "#3650"]
paths: [src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 9d9b1628 kb-factcheck-3893-g2
status: draft
---
The settle window and flat sleep live in the `publishBrick` lambda (RunJob, fluid.cpp) and run for every ready brick of every site on every publish, including bricks the CPU tick skipped: the publish list covers every ready brick of every site, `winTicks` increments per active brick per publish, `FlatSleepDue` runs before the window (on by `FlatSleepOn`), and when the window closes (`kSettleSteps`) the brick is re-judged steady/settled from its bytes and the window's mean column current (`winCol`, summed only on ticks the brick ran); if it ran on none, from its last `colFlow`.

A brick skipped from the kernel list (`RAYLIBGAME_CPU_LOD` #3650 / `RAYLIBGAME_CPU_FAR` - `water.cpu-tick-skipped-bricks`) therefore still ages idle toward sleep and can still be put to sleep by flatness (#2762) or by the settle window (#366): a skipped brick that has a `colFlow` from an earlier run, a flat surface and a current below `SteadyNet()` sleeps by the existing rules without running a kernel. One with an empty `colFlow` is not slept by either of these two rules.

A skipped brick's `colFlow` is not refreshed (no kernel ran), so for a brick skipped all window a stale current at or above `SteadyNet()` keeps it judged flowing (outside lockstep it can turn steady and stay awake) and a stale quiet one lets it sleep. Flat sleep always reads the last `colFlow`.

Design consequence: a skip must not assume the publish-side bookkeeping stops, and its wake paths must cover both the kernel face flags and the publish-side sleep transitions (`Touch` clears `settled`/`steady`/`flatSince` and sets `active`, `idle = 0`).
