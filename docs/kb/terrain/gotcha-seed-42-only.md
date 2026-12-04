---
id: terrain.gotcha-seed-42-only
title: Green on seed 42 is not green on the user's world
kind: gotcha
area: terrain
topics: [testing, rivers, seeds]
sources: ["#2875", "#2847", "#2605", "#1512"]
paths: [tests/scenarios/world_rivers_downstream.cpp]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 b5be3c6c terrain-verify
status: draft
---
Scenarios run on seed 42 unless they set their own. Several river checks that pass there fail on seed 2554 (the user's playtest world):
- `world/rivers-downstream`: the walked surface rises 8.1 m downstream on the longest river (#2875, open, cause not
  known);
- `water/river-on-ground`: 35% of falls hang or sit on a ledge over 3 m (#2847, open).

Two more traps:
- Reproducing the user's world needs the save's world settings file (`<save>.worldgen`), not only the seed; the
  bake hash in the log confirms the match (session-claim).
- A test can pass at the wrong place: `--test-flow-sea` passed on a river mouth (#1512); a river widening was checked
  at a river head (incident 2026-11-22). See `water.gotcha-check-the-spot`.

What to do: for a river or surface change, run the surface scenarios on seed 42 and on 2554, and say which seeds
were run. GUESS thresholds there are budgets, not rulings.
