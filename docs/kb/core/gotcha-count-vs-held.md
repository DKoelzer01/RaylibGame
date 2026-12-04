---
id: core.gotcha-count-vs-held
title: Inventory::count() does not see items with data; use held() for "does the player have X"
kind: gotcha
area: core
areas: [core, lighting, progression, ui-ux]
topics: [inventory, items, item-data]
sources: [src/engine/inventory.h:Inventory::count, src/engine/inventory.h:Inventory::held, src/engine/inventory.h:InvSlot, "docs/notes/incidents.md Recurring patterns 3", "#1462", "#1503", "#1498", "#1446"]
paths: [src/engine/inventory.h, src/engine/inventory.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
Symptom: a composed tool in the selected slot counts as not carried (#1462), draws as an empty glove (#1503), or a
conveyor copies an item with data out of a chest (#1498).

Cause: an item can carry its own record in `InvSlot::data` (parts, quality, sockets, wear, #1446); such a cell holds
exactly one unit and never merges. `int Inventory::count(id)` returns whole units of **plain** items only, by design,
so recipes never spend an item with data.

What to do:
- "Does the player have / hold X": `int held(id)` = `count(id) + countInstances(id)` (inventory.h).
- "How many can a recipe spend": `count(id)`.
- Code that moves or copies stacks must carry `InvSlot::data` (and `heat`) along, or refuse the item.
- In a spec that touches inventories, say which of the two meanings each check has.
