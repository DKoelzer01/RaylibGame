---
id: progression.contract-item-kind-stack
title: items.txt kind sets the stack cap through StackLimit; legacy numbers in that column are ignored
kind: contract
area: progression
topics: [items, inventory, data]
sources: [src/engine/inventory.cpp:StackLimit, src/engine/inventory.cpp:ItemDB::load, resources/data/items.txt]
paths: [src/engine/inventory.cpp, resources/data/items.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 e0103111 kb-batch-10
status: draft
---
`ItemDB::load` (src/engine/inventory.cpp) reads the third field of a resources/data/items.txt row: `tool` or the literal
`1` is a Tool, `block` is a Block, anything else is a Resource. Other numbers there are old stack limits and do nothing.
Resources that are the cost item of a placeable block part are turned into Blocks after loading (`PartItemIsBlock`).

`StackLimit(id)` sets the cap from the kind alone: Tool 1, Block 256, Resource 8192. To change a stack size, change the
kind word or `StackLimit`, never the number.
