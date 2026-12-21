---
id: ui-ux.gotcha-net-scenario-fresh-plot
title: A --host net scenario's save outlives the run: create the plot fresh and clear the target cell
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

**Symptom:** a net scenario that reuses a fixed plot id, or expects an empty plot at a cell, fails on a
later run — parts and plots from an earlier run are still there. The `--host` run's save file in the CWD
`saves/` folder outlives one run (ui-ux.gotcha-host-scenario-save-persists).

**Pattern (tests/scenarios/net_cache_power.cpp, #3907):** create the plot fresh every run —
`PlotSet::plotFor(feet, 0.0f, true)` anchors a NEW plot at the feet (reach 0, create; src/engine/plots.h)
— and clear any part at the target cell (`Plot::partAt` / `Plot::remove`) before placing, so the scenario
is idempotent across runs. Stale animals from earlier runs need the despawn pattern of
ui-ux.gotcha-host-scenario-save-persists.
