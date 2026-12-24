---
id: space.contract-item-matches
title: ItemMatches wildcards and the PartType::Count sentinel
kind: contract
area: space
topics: [inventory, recipes, plots]
sources: ["src/engine/inventory.cpp:ItemMatches", "src/engine/inventory.cpp:Inventory::removeAmount", "src/engine/plots.cpp:PartFromSaveName", "src/space/ptaction.cpp:PtAct_PickPile", "#587"]
paths: [src/engine/inventory.cpp, src/engine/inventory.h, src/engine/plots.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1b75574b kbs1-g1
status: draft
---
`ItemMatches(want, have)` (src/engine/inventory.cpp): exact equality, or `any_planks` (have ends "_planks"), `any_log` (ends "_log"), `any_stone`
(exactly stone, granite, basalt, sandstone, limestone, marble); anything else is false. `IsWildcardItem(name)` tells a wildcard name. `Inventory`'s count and remove calls take a
wildcard id directly (every matching stack without item data). Where one real item is needed (a machine slot), pick
from `inventory.all()` (an unordered map) with a deterministic tie-break: `PtAct_PickPile` (src/space/ptaction.cpp)
takes the biggest matching pile, ties by name. The test helper `Give` (src/space/progression_test.cpp) puts the kind
already in the machine's fuel slot first, then goes biggest pile first.

`PartFromSaveName(name)` (src/engine/plots.cpp) returns `PartType::Count` for an unknown name: test for that sentinel, it is not an error code.
