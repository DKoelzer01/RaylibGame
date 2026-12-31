---
id: space.gotcha-plotset-byid-linear
title: "PlotSet::byId is a linear scan: never call it per plot per frame"
kind: gotcha
area: space
topics: [plots, performance]
sources: [src/engine/plots.cpp:PlotSet::byId, "#3564"]
paths: [src/engine/plots.cpp, src/engine/plots.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1b75574b fact-check
status: draft
---
`PlotSet::byId` (`src/engine/plots.cpp`) scans the `plots` vector linearly. It is fine for the rare duplicate check in
`createAt`, but a per-frame loop that calls it once per plot is O(plots^2). That happened in #3564 step B's
`PlotSet::farUpdate`, which rebuilt each plot's `farSkipTiles` in a second loop that called `byId`. Fix used: `farUpdate`
builds its own id -> `Plot*` map (`plotById`) in one pass and looks plots up there (unit test
`PlotStats.FarUpdateMakesNoByIdCalls`). Elsewhere, do the work inside the single plot loop (it already holds the `Plot*`)
or build such a map.
