---
id: water.deadend-dam-channel-fade
title: Ruled out: the river channel fade does not hold the dam pool up (#2205)
kind: deadend
area: water
topics: [rivers, dams, bench]
sources: ["#2205", "C:/Users/dewey/RaylibGame-p10/build/session-handoff.md 2026-11-30"]
paths: [src/engine/fluid.cpp, src/engine/fluidkernel.cpp]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 fa7f157d water-session
status: reviewed
---
Problem: #2205 (dam bench fails on staging): the pool behind the dam holds above the bench's limit.

Tried (Water session, 2026-11-30, quiet slot, `RAYLIBGAME_EROSION=1 --seed 42 --bench 3 --test-dam`): the channel
detail fade from #1438 on, and off with a scratch switch. Result: 220.18 m both ways (crest 219.44 m, limit crest +
1.5 H = 220.10 m). The fade is **not** the cause.

Also said ruled out on #968: the exact-rounding parity work does not move the dam pool (unverified).

What is left: the simulated weir passes about half the discharge the weir law gives (the pool stands at 1.68 H instead
of 1.5 H). Proposed next step, not done: a 1D weir unit test on the kernel's DamBreak fixture against q = 1.705 H^1.5,
to separate the kernel from the bench (from the issue comment, cut off in the lookup: unverified).
