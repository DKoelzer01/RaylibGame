---
id: progression.data-loading
title: How machines.txt and machine_recipes.txt are read
kind: subsystem
area: progression
topics: [factory, data, recipes, machines]
sources: [src/engine/factory.cpp:LoadMachineDefs, src/engine/factory.cpp:LoadRecipes, src/engine/factory.cpp:MachineByName, src/engine/factory.cpp:TickPlot, resources/data/machines.txt, resources/data/machine_recipes.txt, src/engine/forms.h, src/engine/plots.cpp:PartMachineName, "#1427", "#1614", "#2211"]
paths: [src/engine/factory.cpp, resources/data/machines.txt, resources/data/machine_recipes.txt, resources/data/forms.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 591525d98 coordinator-15
status: reviewed
---
The factory reads both once, in `LoadRecipes` (it returns at once when the table is already filled; it calls
`LoadMachineDefs` first). `RecipeReach_Compute` (`src/space/recipereach.cpp`, for `--test-recipes` and unit tests) parses
`machine_recipes.txt` on its own, so a format change must reach it too.

**`machines.txt`** (`LoadMachineDefs`): one machine per line,
`name | volts | power | EU per tick produced | fuels | water per tick | ports` (at least 4 columns). Power words: none,
fuel, eu, generator, storage, battery, rotation, steam, engine, dynamo, motor, manual, turbine; any other word silently means
none. The optional 7th column declares ports ("N:item_in E:item_out", `Conduit_ParsePorts`; a bad one prints to stderr
and the machine gets the default ports). No row on staging has a 7th column. Lines `fuel <item> <burn ticks>` give burn
times. The name is matched to a part type through `PartMachineName` (`MachineByName`).

**`machine_recipes.txt`** (`LoadRecipes`): `machine | outputs | inputs | ticks | EU per tick | [tier or alt <id>]`
(at least 5 columns). Stacks are `name count`, comma separated; `-` means none. In the outputs column only, `name 0.25%`
is a chance, stored in `kChanceUnit` (10000) parts and paid exactly through a per-machine carry (one gem every 400
stones). Ticks are 20 per second, minimum 1. The 6th column is a tier name (default: the machine's first tier) or
`alt <id>` for a ruin cache's alternate recipe.

**Then, in this order:** machine recipes from the form table (`forms.txt`, only where no row exists for that machine and
output: an explicit row wins); extra recipes from the `gFactoryExtraRecipes` hook (alchemy); tier defaults; the indexes
(`recipesOf`, `wantsOf`, `altWants`); the disassembly index from hand recipes and LV assembler recipes
(`Disassembly_Build`).

**Order is behaviour.** A machine's rows are scattered through the file (macerator rows sit in many places). When a
single machine picks a recipe (`TickPlot`), a usable chosen alternate comes first; else the leftmost input slot that some
usable recipe takes decides, and among that slot's recipes the first in table order wins. A saved machine stores its recipe as a table index, so any added or removed row
shifts later ones (`progression.gotcha-saved-recipe-index`).

**Silent skips.** A machine name with no part, or a recipe row for an unknown machine, is skipped without an error
(`progression.gotcha-unknown-names-skipped`).

**Do not** write `8%` expecting a random roll, or a chance in the inputs column (only outputs parse `%`; an input `8%` is read as count 8). A row is locked
(`ResearchGate_Update`, not in creative) when an output's `research.txt` node is not done (`recipe:<output>`, else
`machine:<output>`; off with `RAYLIBGAME_LADDER=0`) or the tome blocks it (`ResearchGate_TomeBlocksRecipe`).
