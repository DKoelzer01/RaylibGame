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
verified: 2026-12-13 ede4e5f6 kb-water-sleep-3893i
status: draft
---
The settle window and flat sleep live in the `publishBrick` lambda (RunJob, fluid.cpp) and run for every ready brick of every site on every publish, including bricks the CPU tick skipped: the publish list covers every ready brick of every site, `winTicks` increments per active brick per publish, `FlatSleepDue` runs before the window, and when the window closes (`kSettleSteps`) the brick is re-judged steady/settled from its unchanged bytes and its last published `colFlow`.

A brick skipped from the kernel list (`RAYLIBGAME_CPU_LOD` #3650 / `RAYLIBGAME_CPU_FAR` today - `water.cpu-tick-skipped-bricks` - a byte-stable freeze tomorrow) therefore still ages idle toward sleep and can still be put to sleep by flatness (#2762) or by the settle window (#366): a skipped brick whose surface is flat and whose current is below `kSteadyNet` sleeps by the existing rules even though it never ran a kernel.

A skipped brick's `colFlow` is not refreshed (no kernel ran), so a stale current at or above `kSteadyNet` keeps it judged flowing (on the CPU path outside lockstep it can turn steady and stay awake) and a stale quiet one lets it sleep.

Design consequence: a skip must not assume the publish-side bookkeeping stops, and its wake paths must cover both the kernel face flags and the publish-side sleep transitions (`Touch` clears `settled`/`steady`/`flatSince` and sets `active`, `idle = 0`).
