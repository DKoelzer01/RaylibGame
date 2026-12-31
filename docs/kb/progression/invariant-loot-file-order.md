---
id: progression.invariant-loot-file-order
title: "loot.txt entries roll in file order: appending never changes existing rolls"
kind: invariant
area: progression
topics: [loot, data, determinism]
sources: [src/space/structures.cpp:LoadLoot, src/space/structures.cpp:FillLoot, src/space/structures.cpp:Structures_BreakLoot, resources/data/loot.txt]
paths: [resources/data/loot.txt, src/space/structures.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 591525d9 kbp2-g1
status: draft
---
`resources/data/loot.txt` lines are `table | item min-max [chance] | ...`; `LoadLoot` (`src/space/structures.cpp`) appends each entry to `lootTables[table]` in file order, keeping unknown item ids too. `FillLoot` and `Structures_BreakLoot` roll a table's entries in that order from the instance's seed hash stream: `Unit(h) > e.chance` skips an entry (chance defaults to 1, `LootEntry`), then a count in `lo..hi`; an unknown item is skipped only after its draws, so it still consumes them. Because each entry's draws depend only on the seed and the entries before it, appending new entries after the existing ones of a table leaves every earlier roll byte-identical. With RAYLIBGAME_MAGIC=0 the `first_sight_page` entries are still loaded and drawn, so entries after one roll the same with magic off: in the shipped file `ruin_schematic` follows it in `ruin_common`, `ruin_rare` and `dungeon_rare`. See `progression.gotcha-loot-magic-composition`.
