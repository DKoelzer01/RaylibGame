---
id: lighting.gotcha-count-vs-held
title: Inventory::count() does not see items with data
kind: gotcha
area: lighting
topics: [items, inventory, composed]
sources: [src/engine/inventory.h:Inventory::count, src/engine/inventory.h:Inventory::held, "docs/notes/incidents.md Recurring patterns 3", "#1462", "#1503", "#1498"]
paths: [src/engine/inventory.h, src/engine/inventory.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
**Symptom:** the player holds a composed pickaxe or sword and the game acts as if they have none: the tool "is not carried", the first-person view shows an empty glove, a recipe says the tool is missing.

**Cause:** `Inventory::count(id)` counts plain stackable units only (it skips every slot with `hasData()`). `Inventory::held(id)` is `count(id) + countInstances(id)`. Items with a data record are invisible to it on purpose, so a recipe can never spend a player's unique tool as an ingredient.

**What to do:** for "does the player have or hold X" use `Inventory::held(id)` (plain units plus copies with data). Keep `count()` for "how many can a recipe consume".

**History:** #1462 (selected composed tool "not carried"), #1503 (held tool drawn as an empty glove), #1498 (conveyors copied an item with data out of a chest).

**In a spec:** name which of the two the new code calls and why.
