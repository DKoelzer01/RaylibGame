---
id: water.gotcha-waterworks-part-scan
title: Waterworks_Update scans every plot part before its pumps-empty early exit
kind: gotcha
area: water
topics: [waterworks, pumps, frame-cost]
sources: [src/space/waterworks.cpp:Waterworks_Update, src/space/main.cpp]
paths: [src/space/waterworks.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 7887fb74 kb-water-cards-3893f
status: draft
---
`Waterworks_Update` (src/space/waterworks.cpp) is called every frame (src/space/main.cpp) but sits behind an accumulation gate (the `accum < 0.5` check at the top): the work below happens only on the 0.5 s pass.

- **The scan precedes the early exit:** the body walks every plot's parts building the `pipes`, `outlets` and `tanks` cell maps **before** `if (pumps.empty()) continue;` - a pump-less world still pays that scan every accumulation pass.
- **The flood fill is pump-gated and bounded:** each pump's BFS over `seen` stops at a hard-coded cell limit (`seen.size()`), so one pump cannot walk an unbounded network.

**Not:** do not assume a pump-less world skips this pass for free.
