---
id: core.data-files
title: "Content tables in resources/data/*.txt: read at run time, keyed by string ids"
kind: subsystem
area: core
topics: [data, content, items, recipes]
sources: [resources/data/items.txt, src/engine/inventory.cpp:StackLimit, src/engine/inventory.h:ItemDB, src/engine/inventory.h:RetiredItem, src/engine/inventory.h:IsWildcardItem, src/engine/artregistry.h:ArtModels_Init, CMakeLists.txt, "docs/notes/testing.md", "docs/notes/decisions.md Art overhaul (2026-11-29)"]
paths: [resources/data, src/engine/inventory.h, src/engine/inventory.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
Game content lives in text tables under `resources/data/` (59 files at b5be3c6c), "loaded from resources/data/*.txt so
content can change without recompiling" (inventory.h). 59 source files (.cpp and .h) name a `resources/data/` path.

**The files, by what they hold** (names verified; formats differ per file, read the file's first comment line)
- Items and crafting: `items.txt`, `magic_items.txt`, `recipes.txt`, `recipe_unlocks.txt`, `machine_recipes.txt`,
  `machine_tier_recipes.txt`, `forge_patterns.txt`, `forms.txt`, `disassembly.txt`, `composed_classes.txt`, `foods.txt`,
  `gather.txt`, `loot.txt`, `item_glow.txt`.
- Machines and progression: `machines.txt`, `machine_tiers.txt`, `tiers.txt`, `multiblocks.txt`, `conduits.txt`,
  `research.txt`, `quests.txt`, `skills.txt`, `caches.txt`, `cache_openers.txt`.
- World: `bodies.txt`, `bodies_asteroids.txt`, `biomes.txt`, `terrain_materials.txt`, `materials.txt`,
  `part_materials.txt`, `ores.txt`, `ore_families.txt`, `deposits.txt`, `gem_formations.txt`, `trees.txt`, `crops.txt`,
  `fluids.txt`, `map_colours.txt`.
- Creatures and combat: `animals.txt`, `creatures.txt`, `factions.txt`, `projectiles.txt`.
- Space and suit: `ship_parts.txt`, `suits.txt`, `suit_modules.txt`.
- Magic: `aspects.txt`, `alchemy.txt`, `mana.txt`, `foci.txt`, `transmute.txt`, `tome.txt`, `spelltokens.txt`,
  `spellfx.txt`, `spellicons.txt`.
- Presentation: `models.txt` (art models), `help.txt`, `subtitles.txt`, `ambience.txt`, `music.txt`.

**items.txt** (the model for most tables): one item per line, `#` starts a comment, fields separated by `|`:
`id | display name | kind | colour r,g,b | description`. `kind` is `tool`, `block` (placeable parts are blocks) or a
number (a resource; not a stack limit: `StackLimit`, src/engine/inventory.cpp, gives every Resource 8192, a Block 256,
a Tool 1). `ItemDB::load(itemsPath, recipesPath)` reads items and recipes; `loadExtra` adds more files in the
same format, keeping ids already known.

**Rules**
- Items are referred to everywhere by their string `id` (saves, recipes, inventories): **never rename or delete an id**
  that shipped. A removed item gets a mapping in `RetiredItem(id)` so old stacks turn into something.
- `any_*` ids (`any_planks`, `any_log`, `any_stone`) are recipe wildcards matched by `ItemMatches`, not items
  (`IsWildcardItem`): never give one to a player.
- Some tables are positional or carry a saved code (each file's header comment says so): `fluids.txt` (the kind is
  the line's position and is saved: append only, `water.contract-saves`); `ores.txt` (row order is the kind index the
  mesher sends to the shader, at most 255 kinds); `cache_openers.txt` (`n` 1-7 is saved in the cache part: never
  renumber, append); `spelltokens.txt` (the 2-letter code is what saved spell programs store: never reused or
  renamed); `foci.txt` (file order is the tier order); and `bodies.txt`, `projectiles.txt`, `multiblocks.txt`,
  `machine_tiers.txt`: the full list and what each order means is `core.gotcha-positional-data-tables`. Tables not
  named there carry no order note in their header; their loaders were not read: before reordering lines in any
  table, read its header and how its loader assigns ids.
- Files are read relative to the working directory (`core.gotcha-working-directory`), at run time: a data-only change
  needs no rebuild of the game, but unit tests that read `resources/` see the new data.
- A missing optional entry falls back, not crashes, where that was decided: `models.txt` maps an object to an optional
  `.glb`; a missing file draws the code model (decisions.md, 2026-11-29).
- Data is in code_worker's scope (`resources/`): data edits follow the same rule as code (CLAUDE.md).

**Tests:** some unit tests read the shipped tables (`UnitTest::EnsureItemDB()` loads the item and recipe tables; e.g.
`Shrine.TheShrineIsAShippedPartWithAnItemAndARecipe`), so a data change can fail `game_tests` on CI. Which test guards which table: look up
`code_grep("resources/data/<file>", path_glob="src/**")` and read the TEST blocks in that .cpp.

There is no shared parser: no common table or split helper was found in any header, and each subsystem opens and
parses its own file (inventory.cpp, factory.cpp, conduit.cpp, machinetiers.cpp, ores.cpp, trees.cpp...). Formats
differ (`|` fields, `key=value` as in bodies.txt, `page name | title` blocks): do not assume one without reading the
file's header comment and its loader.
