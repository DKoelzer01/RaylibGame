---
id: core.gotcha-inventory-full-offhand
title: Inventory add never fills the off hand but remove still takes from it, and addAmount's remainder can be fractional
kind: gotcha
area: core
topics: [inventory, off-hand]
sources: ["src/engine/inventory.cpp:addAmount", "src/engine/inventory.cpp:addInstance", "src/engine/inventory.cpp:removeAmount", "#1126"]
paths: [src/engine/inventory.cpp, src/engine/inventory.h]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-core-cards-3893zm
status: draft
---
addAmount (src/engine/inventory.cpp) tops up plain stacks in cells 0..kSlots-1, then fills empty cells: tools take the hotbar first then the grid, other items the grid first then the hotbar. kOffHand = kSlots is never FILLED by add. Removal differs: Inventory::removeAmount takes from the preferred cell, then the main grid from its last stacks, then the other hotbar cells, and the off-hand cell last, so remove can take from an off-hand item add never placed. addInstance uses the same fill order and returns -1 with overflowed set when no cell is free; overflowed is set only when units remain. addAmount returns left/100.0, which can be FRACTIONAL for Resource items (they use ToCenti); only tools and blocks come in whole units.
