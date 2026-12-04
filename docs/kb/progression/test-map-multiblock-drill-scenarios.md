---
id: progression.test-map-multiblock-drill-scenarios
title: Scenarios for multiblocks, drills on deposits and cache power locks
kind: test-map
area: progression
topics: [tests, scenarios, multiblocks, drills, caches]
sources: [tests/scenarios/factory_coke_oven_battery.cpp, tests/scenarios/factory_large_macerator.cpp, tests/scenarios/factory_large_boiler.cpp, tests/scenarios/factory_drill_deposit.cpp, tests/scenarios/factory_cache_power.cpp, tests/scenarios/build_multiblock_tank_parts.cpp, tests/scenarios/build_multiblock_ghost.cpp, tests/scenarios/build_multiblock_lamps.cpp, tools/ci/known_failures.txt]
paths: [tests/scenarios/, resources/data/multiblocks.txt, resources/data/deposits.txt, resources/data/cache_openers.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 fa7f157d progression-verify
status: draft
---
Sandbox scenarios; asserts from each file's header and check lines.

| scenario | asserts |
|---|---|
| `factory/coke-oven-battery` | built whole and formed by the wrench (`machine coke_oven`, `parallel 4`): idle before coal; 8 coal in, the first coke comes out as 4 together, all 8 taken |
| `factory/large-macerator` | runs only on its energy hatch: nothing crushed with the generator unfuelled; fuelled, 8 iron ore give the first crushed iron as 12 together |
| `factory/large-boiler` | coal at the item hatch, water at the fluid hatch: heats to 800, a steam engine on a roof hatch drives a shaft and a press that makes iron plates; a firebox light at the door while burning |
| `factory/drill-deposit` | a miner over a deposit within its 128 m reach is Working on an ore; a second miner 3 m away is `TooClose` (8 m spacing) |
| `factory/borehole-rig` | an LV rig is Working; the deposit's units go down; ore = units drawn times the grade (1 to 1.5) |
| `factory/cache-power` | a small cache's power lock (2000 EU at 8 EU per tick, 8 V or more): "Sealed" at 0, "Charging" below full, then opens with E held; `Factory::CacheCharged` is 0 after |
| `build/multiblock-tank-parts` | large tank parts placed layer by layer validate against multiblocks.txt; the wrench forms it, breaking a casing unforms it |
| `build/multiblock-ghost` | E on a lone controller shows the ghost and parts list; "Craft missing" crafts both hatches through the planner; then it validates |
| `build/multiblock-lamps` | controller lamp red unformed, green formed, pulsing when working, red again after a casing breaks |

**Known failures** (`tools/ci/known_failures.txt`): `factory/large-boiler` (firebox light check), and
`build/multiblock-lamps` and `build/multiblock-ghost` in no-render runs. Details:
`progression.test-map-flags-and-flaky`.

Joined-client twin: `net/cache-power`. Unit side:
`progression.test-map-factory-unit` (Multiblocks; Alternates, caches, drills).
