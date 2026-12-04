---
id: terrain.gotcha-stale-bake-cache
title: A cold bake where a cache was expected
kind: gotcha
area: terrain
topics: [erosion, cache, runner, ci]
sources: [src/engine/erosion.h:PlanetErosion, .github/workflows/selfhosted.yml, "docs/notes/incidents.md 2026-11-28", "#2300", "PR #2323", "#2294", "#2434", "PR #2564"]
paths: [src/engine/erosion.cpp, src/engine/voxel.cpp, .github/workflows/selfhosted.yml]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 b5be3c6c terrain-verify
status: draft
---
Symptom: a scenario or `test_join` "hangs" or times out on the runner; a world start takes minutes; the log says
"no usable bake cache at ... (reason): baking".

Causes seen:
- `keepPonds` trimmed the pond list after the bake had hashed itself, so every saved cache failed its own load
  check and every start baked (25+ min under runner load; found through #2300, fixed in PR #2323). Unit test
  `ErosionBake.CacheLoadsAfterThePondTrim`.
- After a version bump the shared `saves/bench.sav.erosion` stayed stale and every planet scenario baked cold
  (incident 2026-11-28).
- A bake version bump, or an A/B env switch that is part of the key (`terrain.bake-cache`).

What to do: read the reject reason in the log first. On the runner a warm-up step bakes once
(`world/stones-per-biome`, #2294); after it `RAYLIBGAME_BAKE_MUST_HIT=1` fails a scenario that bakes cold unless
it carries the tag `bakes` (#2434, PR #2564), as `worldgen/metrics-1` does.
