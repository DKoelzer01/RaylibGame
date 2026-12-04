---
id: lighting.filemap-gameplay
title: File map: creatures, combat, items
kind: filemap
area: lighting
topics: [creatures, combat, items, files]
sources: [src/space/creatures.h, src/space/animals.h, src/space/combat.h, src/space/damage.h, src/space/melee.h, src/space/defense.h, src/space/ranged.h, src/space/projectiles.h, src/engine/itemdata.h, src/engine/composed.h, src/engine/tools.h, src/engine/inventory.h]
paths: [src/space/animals.cpp, src/space/combat.cpp, src/engine/composed.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
| file | holds |
|---|---|
| `src/space/creatures.h/.cpp` | pure creature logic: row parsing, factions, senses, `Brain_Step`, spawn rules, noise; `Creatures_On` |
| `src/space/animals.h/.cpp` | the world side: herds, update, spawn and release, hits on creatures, melee driving, lock-on, drawing, save lines, net snapshots (`AnimalNet`), test hooks |
| `src/space/combat.h/.cpp` | `DamageEvent`, `Combat_Damage` (hits on players), death losses, graves, dropped piles, camera shake |
| `src/space/damage.h/.cpp` | damage types, resistances, status effects, poise; `Combat1_On`, `Combat3_On` |
| `src/space/melee.h/.cpp` | attack phases, weapon classes, weapon stats, sweep, soft lock-on turn; `Combat2_On` |
| `src/space/defense.h/.cpp` | stamina, dodge, shields, parry window; `Combat4_On` |
| `src/space/ranged.h/.cpp` | throw, sling, bow; `gFireRequest`, `ShotPredictor`; `Combat7_On` |
| `src/space/projectiles.h/.cpp` | the projectile core |
| `src/engine/itemdata.h/.cpp` | the per-copy record |
| `src/engine/inventory.h/.cpp` | slots, `count`, `held` |
| `src/engine/composed.h/.cpp` | composed classes, stats, conversion of old tools |
| `src/engine/tools.h`, `src/space/toolwear.h/.cpp` | tool types and tiers, dig rules, wear |
| `src/engine/forge.h/.cpp`, `disassembly.h` | anvil forging and quality grades (`Forge_Grade`), what a disassembler returns (not verified beyond those names) |
| `src/space/lightlevel.*` | light levels creatures and crops read |

**Data (resources/data):** `animals.txt`, `creatures.txt`, `factions.txt`, `loot.txt`, `projectiles.txt`, `composed_classes.txt`, `part_materials.txt`, `items.txt`, `item_glow.txt`, `materials.txt`, `forge_patterns.txt`, `disassembly.txt`.

**Not covered here:** `itemicons.h`, `viewmodel.h` (look them up before specifying work on icons or the first-person model).

**Scenarios:** `tests/scenarios/combat_*.cpp`, `creatures_*.cpp`, `tools_composed_convert.cpp`. The file name is not the scenario name: `creatures_spawn.cpp` holds `creatures/cave-spawn`, `creatures_arena.cpp` holds `creatures/arena-thornback` and `-old`, `combat_throw.cpp` holds four scenarios. Look names up with a search for `SCENARIO("`.

Unit tests sit at the bottom of the .cpp they test, inside `RAYLIBGAME_UNIT_TESTS`.
