---
id: ui-ux.gotcha-net-scenario-fresh-plot
title: A net scenario places parts in a plot it created, with the target cell cleared
kind: gotcha
area: ui-ux
topics: ["multiplayer", "scenarios", "testing"]
sources: ["tests/scenarios/net_cache_power.cpp", "src/engine/plots.h:plotFor", "#3907"]
paths: ["tests/scenarios/net_cache_power.cpp", "src/engine/plots.h"]
confidence: code-verified
supersedes: []
verified: 2026-12-13 8d1bcd14 UI/UX
status: draft
---

Since #4546 a scenario's `--host` save is deleted at setup (ui-ux.gotcha-host-scenario-save-persists), so plots and parts no longer carry over from an earlier run.

**Pattern (tests/scenarios/net_cache_power.cpp, #3907):** still create the plot you use with
`PlotSet::plotFor(feet, 0.0f, true)` (reach 0, create: a NEW plot at the feet; src/engine/plots.h) instead of
assuming a fixed plot id, and clear any part at the target cell (`Plot::partAt` / `Plot::remove`) before placing.
