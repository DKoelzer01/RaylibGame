---
id: progression.test-map-factory-scenarios
title: Scenarios for machines, statistics, the summary, belts and the anvil
kind: test-map
area: progression
topics: [tests, scenarios, factory, belts, tiers]
sources: [tests/scenarios/factory_stats.cpp, tests/scenarios/factory_summary.cpp, tests/scenarios/factory_belts.cpp, tests/scenarios/factory_belt_tool.cpp, tests/scenarios/factory_alt_recipe.cpp, tests/scenarios/factory_disassembly.cpp, tests/scenarios/factory_assembler_pick.cpp, tests/scenarios/factory_tiers_ui.cpp, tests/scenarios/factory_gem_byproduct.cpp, tests/scenarios/factory_anvil_repair.cpp, tests/scenarios/factory_anvil_workpiece.cpp, tests/scenarios/factory_anvil_minigame.cpp, tools/ci/scenario_owners.txt]
paths: [tests/scenarios/, tools/ci/scenario_owners.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dbbcdab67 kbp3-g2
status: reviewed
---
23 `factory/` scenarios in `tests/scenarios/factory_*.cpp` (`factory_drill_deposit.cpp` holds two;
`factory_summary.cpp` is `factory/summary-ingame`). All run in the sandbox world on the deweyserver runner; several
call `Factory::SetSpeed(20)`. Asserts are from file headers and check lines.

| scenario | asserts |
|---|---|
| `factory/stats` | 10 stone used, 20 sand made, 10 stone and 16 coal in by hand, 20 sand out; EU used = 10 x 100 ticks x 4 EU |
| `factory/summary-ingame` | 90 s near, camera 2.5 km away for 180 s: sand made away <= near rate (+1 craft) and >= 80% of it; Statistics marks it estimated |
| `factory/belts` | a belt through `Plot::addBelt` and `Factory::Sync` carries stone from chest A to chest B: all 12 stone arrive, in 2 to 6 s |
| `factory/belt-tool` | a scripted drag snaps both ends to the chests' item ports; a run through a chest is refused; placing charges conveyors, removing refunds |
| `factory/alt-recipe` | E on a coke oven picks the team's alternate (`packed_coke`) only once known, and back to none |
| `factory/disassembly` | LV assembler in Disassemble: never more than the 8 wires and 4 tubes that went in; a steel plate and research packs refused; no sim-clock stall (under 15 s wall) |
| `factory/assembler-pick` | the "Makes" pick is in the machine view: `lv_pack`, then `basic_circuit`, then none |
| `factory/tiers-ui` | an MV assembler is `PartType::LvAssembler` with material 1 and item `mv_assembler`; an LV recipe in it takes 80 ticks (half of 160); the screen text is not checked |
| `factory/gem-byproduct` | 800 granite in an LV macerator: 1600 sand, exactly 2 amethyst and 4 quartz |
| `factory/anvil-repair` | two strikes repair a worn sword by half its durability, ruby kept, ingot used; a gem taken out |
| `factory/anvil-workpiece` | `BuildTool_AnvilRmb`: oak log refused, bloom put on, taken off, forged to an ingot taken first |
| `factory/anvil-minigame` | an ingot on the anvil with a hammer head picked starts a forge session; the player's strokes pay Smithing XP; the head is not done until `ForgeFinish`; its quality is 100 or more, within the player's skill cap (105 at Smithing 1) |

Rotation: `progression.test-map-rotation-scenarios`. Multiblocks, drills, caches:
`progression.test-map-multiblock-drill-scenarios`. Building and the rest of the owner pattern:
`progression.test-map-build-misc-scenarios`. Flaky ones: `progression.test-map-flags-and-flaky`.
