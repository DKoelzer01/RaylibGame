---
id: progression.filemap-data
title: Which data files drive progression
kind: filemap
area: progression
topics: [data, recipes, items, machines]
sources: [resources/data/machines.txt, resources/data/machine_recipes.txt, resources/data/recipes.txt, resources/data/items.txt, resources/data/machine_tiers.txt, resources/data/conduits.txt, resources/data/multiblocks.txt, resources/data/tiers.txt, resources/data/research.txt, resources/data/recipe_unlocks.txt, resources/data/forms.txt, resources/data/deposits.txt, resources/data/cache_openers.txt, resources/data/support.txt, src/engine/support.cpp:Support_LoadTable, resources/data/loot.txt, src/space/structures.cpp:LoadLoot]
paths: [resources/data/machines.txt, resources/data/machine_recipes.txt, resources/data/recipes.txt, resources/data/items.txt, resources/data/support.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 42c3d624 kb-review-set-A
status: reviewed
---
All in `resources/data/`. Formats are quoted from each file's header comment. `#` starts a comment.

| file | one line is |
|---|---|
| `items.txt` | `id \| display name \| kind (tool or 1 = a tool, block, anything else = a resource) \| colour r,g,b \| description` |
| `recipes.txt` | hand recipe: `output count = input count, input count ...` (`any_stone`, `any_planks` groups exist) |
| `machine_recipes.txt` | `machine \| outputs \| inputs \| ticks \| EU per tick \| [tier or alt <id>]` |
| `machines.txt` | `part \| volts \| power \| EU per tick produced \| fuels \| water \| ports`; `fuel <item> <ticks>` |
| `machine_tiers.txt` | `tier`, `overclock`, `yield` and `successor` lines, and one line per machine family (`<machine> \| <first tier> \| <tiers>`) |
| `machine_tier_recipes.txt` | each tier variant's own hand recipe (recipe lines as in `recipes.txt`; not read beyond its header) |
| `forms.txt` | `hand <shape> \| ...` and `machine <shape> \| <machine> \| ... \| ticks \| EU/t`, applied to every material with that shape |
| `materials.txt`, `part_materials.txt` | metals and their forms; composed tool parts (not read) |
| `multiblocks.txt` | `casing`, `hatch`, `multiblock ... end` blocks (casing, hatch and controller order is saved: append only) |
| `conduits.txt` | `cable`, `pipe`, `belt`, `tube` materials: units, volts, flow, speed |
| `support.txt` | sideways support in pieces per build material (#3728): `<material name> \| <pieces>` lines, read by `Support_LoadTable` (src/engine/support.cpp) into `gSideways`, matched by `GetBuildMaterial(i).name`; `Support_Sideways()` hands the table out. Unlisted materials get 0; every shipped value is a GUESS until a playtest, as the file's own header says |
| `tiers.txt` | `tier \| name \| gate item \| hint`, `task` and `milestone` lines |
| `research.txt` | `node ...` lines |
| `recipe_unlocks.txt` | `output \| task` extra unlock conditions |
| `disassembly.txt` | `lv_ladder_tier`, `hand`, `wildcard`, `heads`, `exclude`, `exclude_suffix` and composed `part` lines |
| `deposits.txt` | `pool <band> <small> <medium> <large> <grade>`, `rare <factor> <ores>`, `drill <part> <reach m> <spacing m>` |
| `ore_families.txt`, `ores.txt` | where ore is (terrain's side) |
| `caches.txt`, `cache_openers.txt` | `cache <kind> ...` reward weights; `opener <n> <id> power/tool/part ...` and `default` lines (opener numbers are saved: append only) |
| `loot.txt` | structure loot tables: `table_name \| item min-max [chance] \| ...` (ruin_common, ruin_rare, dungeon_rare, dungeon_key, mine_cache, camp_supplies, hunter_camp, crash_tech, pod_supplies, hauler_cargo, wonder_gifts, crate_loot, crater_gifts, machine_scrap, ruin_scraps); read by `LoadLoot` (src/space/structures.cpp), which silently drops an entry whose item the itemDB does not know. Creature drops are NOT in loot.txt: they are the drops column of resources/data/animals.txt (src/space/animals.cpp) |
| `models.txt` | `model part:<item> <file>.glb`: the art model of a part (Art owns it) |
| `aspects.txt`, `alchemy.txt`, `mana.txt`, `transmute.txt`, `magic_items.txt`, `tome.txt` | magic data |
| `quests.txt`, `skills.txt`, `gather.txt`, `fluids.txt`, `composed_classes.txt`, `forge_patterns.txt` | not read for this card |

Times are ticks at 20 per second unless a file says seconds (`research.txt` `time` is seconds per unit).
Many values are marked GUESS in the files: keep the marker until the user confirms.
