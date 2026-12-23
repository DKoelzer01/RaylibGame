---
id: progression.gotcha-loot-magic-composition
title: "LoadLoot drops unknown items: the magic flag changes loot composition and some later rolls"
kind: gotcha
area: progression
topics: [loot, magic, tests]
sources: [resources/data/loot.txt, src/space/structures.cpp:LoadLoot, src/space/animals.cpp, "#3792"]
paths: [resources/data/loot.txt, src/space/structures.cpp, src/space/animals.cpp, src/space/main.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 37dbf6d2b kb-progression1-factcheck
status: draft
---
`resources/data/loot.txt` has one magic item, `first_sight_page`; its header comment says magic items come last, but other
entries now follow it. `LoadLoot` (`src/space/structures.cpp`) silently drops any entry whose item is unknown to the item DB, and magic items
exist only when magic is on (`main.cpp` loads `magic_items.txt` under `Magic_Enabled`). So `RAYLIBGAME_MAGIC` on or off
activates or removes the `first_sight_page` rows in `ruin_common`, `camp_supplies` (weight 0.1), `ruin_rare` (0.3),
`dungeon_rare` and `dungeon_key`. Rolls before it in a table are unchanged; rolls after it shift (`FillLoot`):
`ruin_schematic`, and the component and blueprint rows later appended to `ruin_common`, `ruin_rare` and `dungeon_rare`.
Creature essence drops are flagged `magicOnly` and skipped when `Magic_Enabled()` is false (`src/space/animals.cpp`). When a loot-count or item-count test changes after a magic
flip (magic is on by default since #3792), check these tables before touching expectations.
