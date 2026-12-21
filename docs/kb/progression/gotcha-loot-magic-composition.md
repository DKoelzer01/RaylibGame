---
id: progression.gotcha-loot-magic-composition
title: loot.txt puts magic items last and LoadLoot drops unknown items: the magic flag changes loot composition
kind: gotcha
area: progression
topics: [loot, magic, tests]
sources: [resources/data/loot.txt, src/space/structures.cpp:LoadLoot, src/space/animals.cpp, "#3792"]
paths: [resources/data/loot.txt, src/space/structures.cpp, src/space/animals.cpp, src/space/main.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 ddcb6fa9 kb-review-6
status: draft
---
`resources/data/loot.txt` places its magic entries (`first_sight_page`) LAST in each drop table (see the header comment).
`LoadLoot` (`src/space/structures.cpp`) silently drops any entry whose item is unknown to the item DB, and magic items
exist only when magic is on (`main.cpp` loads `magic_items.txt` under `Magic_Enabled`). So `RAYLIBGAME_MAGIC` on or off
activates or removes the `first_sight_page` rows in `ruin_common`, `camp_supplies` (weight 0.1), `ruin_rare` (0.3),
`dungeon_rare` and `dungeon_key`; rolls before a magic entry in a table are unchanged. Animal essence drops are
`magicOnly`-gated the same way (`src/space/animals.cpp`). When a loot-count or item-count test changes after a magic
flip (magic is on by default since #3792), check these tables before touching expectations.
