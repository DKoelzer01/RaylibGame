---
id: progression.ladder-and-migration
title: The tier ladder (tiers.txt tasks, recipe unlocks) and the save migration
kind: subsystem
area: progression
topics: [ladder, tiers, quests, saves]
sources: [resources/data/tiers.txt, resources/data/recipe_unlocks.txt, src/space/recipebook.h, src/space/laddermigrate.h, src/space/laddertasks.cpp, src/space/craftplan.h, "#1271", "#1272", "decisions.md 2026-11-19"]
paths: [resources/data/tiers.txt, resources/data/recipe_unlocks.txt, src/space/recipebook.cpp, src/space/laddermigrate.cpp, src/space/laddertasks.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 fa7f157d progression-verify
status: draft
---
**Tiers** (`resources/data/tiers.txt`, shown as Current Objectives): `tier | name | gate item | hint`, with indented
`task | <kind and target> | text` lines. Task kinds: `get <item> <n>` (obtained, ever), `place <item>`,
`do <event> <n>`, `orbit`, `visit moon|ring`. A tier opens the next when all its tasks are done. Tiers 0 to 2 are task
milestones (0 Primitive, 1 Copper and bronze, 2 Iron and rotation); from tier 3 (Steam and steel) the tier also needs its
core research and a `milestone` hand-in (`progression.research-and-gate`). Tasks that watch the factory (for example
`do wheel_press 300`: 300 s of a press turning) are counted in `src/space/laddertasks.cpp`.

**Recipe knowledge** (`src/space/recipebook.h`): a recipe is known once every ingredient has been discovered (held at
least once); `recipe_unlocks.txt` (`output | task`) adds a condition; the research gate and, with magic, the tome page add more
(all three in `RecipeBook_Unlocked`). Creative mode
knows everything. Recursive hand crafting (`src/space/craftplan.h`) plans through known hand recipes only; an ingredient
only a machine makes counts as missing.

**Migration** (#1272 (save migration to the new tier ladder), `src/space/laddermigrate.h`): a save from before the
ladder is migrated once per team (`ladderMigrated`): tiers are mapped, nodes and milestones granted. The removed 8 V
machines (forge hammer, alloy smelter, steam macerator) each become a chest holding the machine
itself and what it held (`LadderMigrate_RemovedMachineHook`, default `LadderMigrate_RefundIntoChest`;
`LadderMigrate_IsRemovedMachine`). It runs from the save load (`LadderMigrate_World`). Their rows still exist in `machines.txt`.

**Rulings.** Research gates hand recipes, machine placement and machine recipes; the macerator's core node is at tier 4;
tier 4 adds an LV assembler (decisions.md, 2026-11-19 to 21 block).

**Do not** renumber tiers or rename a tier's tasks without a migration step: `ResearchState` and quest progress are
saved by tier and name. End-to-end check: `--test-progression` (`src/space/progression_test.cpp`), see
`progression.test-map-flags-and-flaky`.
