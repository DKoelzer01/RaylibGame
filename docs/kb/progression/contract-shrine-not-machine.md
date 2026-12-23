---
id: progression.contract-shrine-not-machine
title: "machine:shrine is a tome gate key, not a machines.txt row: the shrine is a PartType"
kind: contract
area: progression
topics: [tome, magic, shrine]
sources: [resources/data/tome.txt, src/space/tome.cpp:Tome_MachineAllowed, src/space/shrine.cpp, "#2402"]
paths: [resources/data/tome.txt, src/space/tome.cpp, src/space/shrine.cpp, resources/data/recipes.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 37dbf6d2 kb-factcheck-progression1-3893
status: draft
---
The `shrine` page of `resources/data/tome.txt` carries `unlocks machine:shrine`, but `machines.txt` has no shrine row:
`machine:<id>` is a tome gate key, checked by `Tome_MachineAllowed` (`src/space/tome.cpp`, `tome.h`). The shrine is
`PartType::Shrine` (`src/space/shrine.cpp`, `shrine.h`; `PartItem` maps it to "shrine"), the placeable item `shrine`
(`items.txt`), crafted by the `recipes.txt` row `shrine 1 = stone 20, fibre 4` (#2402). Docs or specs that call the shrine
a machine or cite a `machines.txt` row for it are wrong.
