---
id: progression.gotcha-loot-magic-composition
title: "LoadLoot keeps unknown items: the magic flag only skips the insert, so later rolls stay the same"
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
entries now follow it. `LoadLoot` (`src/space/structures.cpp`) keeps every entry, including ones whose item is unknown to
the item DB. Magic items exist only when magic is on (`main.cpp` loads `magic_items.txt` under `Magic_Enabled`), so with
magic off the `first_sight_page` rows in `ruin_common`, `camp_supplies` (weight 0.1), `ruin_rare` (0.3), `dungeon_rare`
and `dungeon_key` still load. `FillLoot` and `Structures_BreakLoot` draw for each entry and only then skip the insert for
an unknown item, so the entry consumes its draws either way and every other entry rolls the same with magic on or off:
`ruin_schematic`, and the component and blueprint rows later appended to `ruin_common`, `ruin_rare` and `dungeon_rare`.
Creature essence drops are flagged `magicOnly` and skipped when `Magic_Enabled()` is false (`src/space/animals.cpp`). When a loot-count or item-count test changes after a magic
flip (magic is on by default since #3792), check these tables before touching expectations.
