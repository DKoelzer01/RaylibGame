---
id: space.state
title: Where Space stands (2026-12-04)
kind: state
area: space
topics: [state, plan13, open-issues]
sources: [docs/queues/space.txt, tools/ci/nightly_scenarios.txt, "#1262", "#1273", "#1275", "#1276", "#1278", "#1279", "#1709", "#1132", "#2000", "#2751", "#336", "#2358", "#2465"]
paths: [docs/queues/space.txt, tools/ci/nightly_scenarios.txt]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 1223afdc Space
status: reviewed
---
Dated 2026-12-04, staging 1223afdc. Issue states and board Status values read from the issues that day.

**Done and in staging (code checked):** the data-driven system with world files; Luna; the 60,000-rock ring; rockets
with autopilot, heat, damage, warp and frame saves; stations on Kepler orbits with deploy, dock, fuel transfer and
the dock aid; room-based station air; Hatch and Airlock parts (`kNetProtocol` 88); the star as stage 1 behind
`RAYLIBGAME_STAR`; landing on Luna by autopilot.

**Open, in queue order (`docs/queues/space.txt`; its notes are older than the code):**
- #1275 (Plan 13 step 3: stations v2), In progress. Left: gradual pressure and breaches, part damage on stations, a station thruster, modules and dock ports.
  Now in: the pressure-seal suit module.
- #1276 (Plan 13 step 4: Luna as a real destination), In progress. Left: regolith and helium-3, lander parts,
  low-gravity mining, and the tier 8 entries (`space.contract-progression-tiers`).
- #1278 (Plan 13 step 5: per-body erosion bake and region saves), Backlog; waits on Terrain.
- #1279 (Plan 13 step 6: the Belt and the manoeuvre planner, tier 9), Backlog; waits for step 1 and frames.
- All Backlog: #1280 (step 7: Tempest, gas skimming and fusion, tier 10), #1281 (step 8: Ashfall, tier 11), #1282
  (step 9: Frost, Glacies and Cinder), #1283 (step 10: Vigil and the relic), #1284 (step 11: the fold drive, tier
  15). They depend on steps 1, 2 and 5 and on body frames (#667, Plan 11 body frames).
- #1273 (Plan 13 step 1: the star as a body), In review. Left: the disc's size on screen; Terra's real orbit waits
  for frames.
- #1262 (Plan 13: Space) is the tracking issue.

**Known test problems:**
- `space/luna-walk` is quarantined until 2026-12-12 under #2000 (space/luna-walk fails on the runner: the player leaves Luna on a jump), In review.
  #2751 (space/luna-walk dies of vacuum on the runner): open, no board fields; its test fix is in staging.
- #1709 (--test-station reaches no orbit): open, In review, labelled "fixed in open PR".
- #1132 (--test-orbit crashes into the surface at once): open, Backlog. The bench has no PASS/FAIL gate
  (`space.test-map-benches`).

**Not started:** multiplayer rockets and stations (#336 MP: vehicles, rockets and stations with several players;
#2358 MP phase 3 leftovers); models for some rocket and station parts (#2465, parts with no model; Art).

**Provisional values (GUESS) waiting for the user:** the star's radius and distance, `StationAir::kLeak`, the hatch
recipe cost.
