---
id: progression.test-map-build-misc-scenarios
title: Scenarios for building on plots, crafting, skills, farming, and neighbours that run the factory
kind: test-map
area: progression
topics: [tests, scenarios, building, crafting, multiplayer, perf]
sources: [tests/scenarios/build_tile_walk.cpp, tests/scenarios/build_tile_ledges.cpp, tests/scenarios/build_ladder_stack.cpp, tests/scenarios/machines_campfire_fire.cpp, tests/scenarios/craft_recursive.cpp, tests/scenarios/skills_perks.cpp, tests/scenarios/farm_till_rmb.cpp, tests/scenarios/net_belts.cpp, tests/scenarios/net_belt_edit.cpp, tests/scenarios/determinism_state_hash.cpp, tests/scenarios/perf_factory_base.cpp, tools/ci/scenario_owners.txt, tools/ci/nightly_scenarios.txt]
paths: [tests/scenarios/, tools/ci/scenario_owners.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dbbcdab6 kb-progression3-g1
status: reviewed
---
`tools/ci/scenario_owners.txt` routes `^(factory|build|contraption|machines|research|magic|skills|craft|farm|recipes)/`
to Progression (also `progression/`, `building/` and `balance/t0-hand-gather-cap`; the first matching line wins).
Asserts from the file headers (check lines not read for this card).

**Progression's by that pattern**
- `build/tile-walk`, `build/tile-walk-planet` (one function, sandbox and planet): walking a 36-cell brick floor has no
  catch on seams, a 0.25 m slab step is climbed, never moving backwards, a wall is slid along.
- `build/tile-ledges`, `build/tile-ledges-planet`: walking into a wall, chest or furnace: velocity never pushed back
  (>= -0.05 m/s), sideways <= 0.15 m/s, upward <= 0.3 m/s; a 0.5 m cube is a wall.
- `build/ladder-stack`: four ladders stack in one column on each of four wall facings.
- `machines/campfire-fire`: a campfire is lit or put out with or without food; lit with fuel and a log it cooks.
- `craft/recursive-circuit`: one request queues 4 wire, 2 tubes, 4 wire, the circuit; raw materials are used up.
- `skills/perks-act`: each perk family changes its number, measured through game code.
- `farm/till-rmb`: a hoe's RMB tills through `TerrainTool_Update`; a shovel and a pickaxe till nothing.

`build/tile-walk-planet` is quarantined and `build/tile-ledges-planet` (158 s) is full-tier only
(`tools/ci/nightly_scenarios.txt`).

**Neighbours that exercise the factory (other owners)**
- `net/belts`, `net/belt-edit`, `net/cache-power`, `net/team-store`, `net/magic-state`, `net/alchemy-phial` (UI/UX):
  host against an in-process client; they note SKIP and pass without a GameNetworkingSockets build.
- `determinism/state-hash` (Tools): 200 factory ticks of a crank, gearbox and millstone hashed against
  `tests/scenarios/golden_hashes.txt`; a rule change needs `RAYLIBGAME_GOLDEN_UPDATE=1` and a reason in the PR.
- `perf/factory-base` (300 machines, budgets in `tools/ci/perf_budgets.txt`) and `perf/factory-scale` (default 5000
  machines, `RAYLIBGAME_FACTORY_N`, report only) (Tools).
- `visual/belts`, `visual/machine-states`, `visual/siphon-stream` (L&G).
