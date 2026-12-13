---
id: progression.test-map-research-magic-unit
title: Unit test suites for research, the ladder, crafting plans and magic crafting
kind: test-map
area: progression
topics: [tests, unit, research, ladder, magic, alchemy]
sources: [src/space/research.cpp, src/space/researchgate.cpp, src/space/laddermigrate.cpp, src/space/laddertasks.cpp, src/space/craftplan.cpp, src/space/alchemy.cpp, src/space/mana.cpp, src/space/transmute.cpp, src/space/magicmachines.cpp, src/space/manafield.cpp, src/space/belttool.cpp, src/space/cacherewards.cpp, src/space/progression_test.cpp]
paths: [src/space/research.cpp, src/space/researchgate.cpp, src/space/laddermigrate.cpp, src/space/craftplan.cpp, src/space/alchemy.cpp, src/space/mana.cpp, src/space/transmute.cpp, src/space/magicmachines.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 59939ba6 delegate-p2-3893
status: draft
---
Suite names and counts are exact; "pins" is read from the test names, bodies not read. All in `src/space/`.

| suite (tests) | file | pins |
|---|---|---|
| `Research` (7) | `research.cpp` | the table validates; state round-trips through its save lines; labs run the queue head they can |
| `ResearchGate` (7) | `researchgate.cpp` | off it gates nothing, on it gates a node's unlocks until done; a tier 8 milestone is optional, tier 9 not allowed |
| `ResearchTab` (1) | `researchtab.cpp` | `(asserts unverified)` |
| `LadderMigrate` (5) | `laddermigrate.cpp` | old tiers map to the new ladder; runs once; only the 8 V machines are removed; a removed machine becomes a chest in place |
| `LadderTasks` (1) | `laddertasks.cpp` | `(asserts unverified)` |
| `CraftPlan` (11) | `craftplan.cpp` | multi-level plans, carried intermediates first, shortages named, cycles end, groups |
| `Alchemy` (12) | `alchemy.cpp` | mixer, circle and coil recipes follow the algebra; a run carries one aspect; mixing refused |
| `Mana` (5), `ManaInt` (1) | `mana.cpp` | the algebra follows the doc; `IntegerConversions` |
| `Transmute` (6) | `transmute.cpp` | transmute.txt loads; points, rates, costs, hand strain |
| `MagicMachines` (4) | `magicmachines.cpp` | a siphon fills its node's jar; `SiphonsTakeTurns` |
| `ManaField` (4) | `manafield.cpp` | the same seed gives the same field |
| `BeltTool` (5) | `belttool.cpp` | routes straight or one corner; ends snap to chest face ports; floating and crossing runs refused; tube mode places tube runs (`TubeModePlacesTubeRuns`) and plans one for the drag ghost |
| `Caches` (2) | `cacherewards.cpp` | a cache gives the team research units, alternates, a tome page |

Also `MachineLook` (1, `machinemodels.cpp`) and `MachineSounds` (3, `machinesounds.cpp`). UI/UX's: `Tome` (13,
`tome.cpp`), `TomeTab` (2, `tometab.cpp`).

**Pure functions testable without the game:** `Alchemy_PlanRun`, `Research_Validate`, `MagicMachines_SiphonsTurn`,
`Mana_CombineMeasures`, the craft planner (`src/space/craftplan.h`).

**End to end:** `--test-progression` (`progression.test-map-flags-and-flaky`).
