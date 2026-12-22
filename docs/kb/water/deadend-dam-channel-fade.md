---
id: water.deadend-dam-channel-fade
title: "Ruled out: the river channel fade does not hold the dam pool up (#2205)"
kind: deadend
area: water
topics: [rivers, dams, bench]
sources: ["#2205 comments 2026-11-30 and 2026-12-07"]
paths: [src/engine/fluid.cpp, src/engine/fluidkernel.cpp]
confidence: doc-derived
supersedes: []
verified: 2026-12-22 1d40db8b kb-factcheck-3893
status: reviewed
---
Problem (2026-11-30, #2205): in the dam bench the pool behind the dam held above the bench's limit.

Tried (Water session, 2026-11-30, quiet slot, `RAYLIBGAME_EROSION=1 --seed 42 --bench 3 --test-dam`): the channel
detail fade from #1438 on, and off with a scratch switch. Result: 220.18 m both ways (crest 219.44 m, limit crest +
1.5 H = 220.10 m). The fade is **not** the cause.

Reading then: the simulated weir passed about half the discharge the weir law gives (the pool stood at 1.68 H instead
of 1.5 H).

These numbers are for that day's site: a 2026-12-07 comment on #2205 says terrain changes have since moved it.
