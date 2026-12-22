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
verified: 2026-12-16 b035575d Local worker 23
status: draft
---
`resources/data/loot.txt` lines are `table | item min-max [chance] | ...` (CRLF); `LoadLoot` (`src/space/structures.cpp`) appends each entry to `lootTables[table]` in file order and silently drops unknown item ids (`itemDB.find` guard). `FillLoot` and `Structures_BreakLoot` roll a table's entries in that order from the instance's seed hash stream: `Unit(h) > e.chance` skips an entry (chance defaults to 1, `LootEntry`), then a count in `lo..hi`. Because each entry's draws depend only on the seed and the entries before it, appending new entries after the existing ones of a table leaves every earlier roll byte-identical. Keep magic `first_sight_page` entries last in a table: with RAYLIBGAME_MAGIC=0 they are left out at load, and `FillLoot`'s ley-line check consumes no further draws. See `progression.gotcha-loot-magic-composition`.
