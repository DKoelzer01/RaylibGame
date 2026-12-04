---
id: progression.invariant-data-items-not-automated
title: Items with instance data are never moved by automation
kind: invariant
area: progression
topics: [factory, items, inventory]
sources: [src/engine/factory.cpp:TickPlot, "#1446", "#1498", "#1462", "decisions.md 2026-11-19", "docs/notes/incidents.md"]
paths: [src/engine/factory.cpp, src/engine/inventory.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 fa7f157d progression-verify
status: draft
---
An item with its own data (a composed tool, a forged item with quality: saved as `name|record`) can sit in a chest, but
conveyors, belts and machines refuse it. The one exception is an assembler set to Disassemble (ruling: factory slots,
#1446 (per-item instance data) option 2b, decisions.md 2026-11-19 to 21 block).

Machines that make composed items make copies at a fixed 100% quality.

**Guards:** `Factory.AChestKeepsAnItemsRecordAndOnlyADisassemblerTakesOne`,
`Factory.AMachineMakesComposedCopiesAndConveyorsLeaveRecordsAlone`.

**History:** #1498 (conveyors could copy an item with data out of a chest): the item net moved the name and count and
duplicated the record.

**If broken:** records are duplicated or lost (a unique tool becomes two, or a plain one).

**Related trap:** `Inventory::count()` does not see items with data; use `held()` for "is the player carrying it"
(#1462 (a composed tool in the selected slot counts as not carried), incidents.md recurring pattern 3).
