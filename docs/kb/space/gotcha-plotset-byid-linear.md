---
id: space.gotcha-plotset-byid-linear
title: PlotSet::byId is a linear scan: never call it per plot per frame
kind: gotcha
area: space
topics: [plots, performance]
sources: [src/engine/plots.cpp:PlotSet::byId, "#3564"]
paths: [src/engine/plots.cpp, src/engine/plots.h]
confidence: code-verified
supersedes: []
verified: 2026-12-12 ddcb6fa9 kb-review-6
status: draft
---
`PlotSet::byId` (`src/engine/plots.cpp`) scans the `plots` vector linearly. It is fine for the rare duplicate check in
`createAt`, but a per-frame loop that calls it once per plot is O(plots^2): at about 2000 plots it measured +14 ms a frame
(cpu:parts 14 -> 28 ms in the away view, no draws) in #3564 step B's `farUpdate`, which rebuilt each plot's `farSkipTiles` in
a second loop that called `byId`. Fix used: do the work inside the single plot loop (it already holds the `Plot*`), or
memoize per plot keyed by `Plot::farVersion`. If a per-id lookup is really needed per frame, add an id -> index map to
`PlotSet` instead of scanning.
