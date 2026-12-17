---
id: lighting.contract-part-materials-columns
title: part_materials.txt column order; sockets column 8, tier column 4
kind: contract
area: lighting
topics: [part-materials, composed, tools]
sources: ["resources/data/part_materials.txt", "src/engine/composed.cpp:Composed_Stats", "src/engine/tools.cpp:ToolOf", "#423"]
paths: [src/engine/composed.cpp, src/engine/tools.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 kbcards-lighting-3c
status: draft
---
A resources/data/part_materials.txt row is: material | name | r,g,b | tier | hardness | toughness | density | sockets | factor. Tier is column 4 (stone 1, bronze 2, iron 2, steel 3, titanium 4), sockets column 8 (stone 0, bronze 1, iron 0, steel 2, titanium 2). Composed_Stats (src/engine/composed.cpp) sets sockets to the max of head, binding and the item's "k" field, and parses gem rows up to that count. Tool tier is clamped to 1..4, or 0 for Hands; ToolOf (src/engine/tools.cpp) falls back to a default ToolSpec for an unknown tier, and per #1271 L2 bronze digs as iron.
