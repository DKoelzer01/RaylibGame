---
id: progression.invariant-data-items-not-automated
title: Items with instance data are never moved by automation
kind: invariant
area: progression
topics: [factory, items, inventory]
sources: [src/engine/factory.cpp:TickPlot, "#1446", "#1498", "#1462", "decisions.md 2026-11-19", "docs/notes/incidents.md", src/engine/factory.cpp:ApplyLayout, "#3471"]
paths: [src/engine/factory.cpp, src/engine/inventory.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 ce0e85ca kb-batch-11
status: reviewed
---
An item with its own data (a composed tool, a forged item with quality: saved as `name|record`) can sit in a chest, but
conveyors, belts and machines refuse it. A player can put one into two machines: an anvil (a composed copy, to repair it
or take a gem out, #1219) and an assembler set to Disassemble (ruling: factory slots,
#1446 (per-item instance data) option 2b, decisions.md 2026-11-19 to 21 block).

The first copy a machine makes of a composed item carries the machine's own quality; later copies are a fixed 100. `TickPlot` builds the record from `m.quality` (`Composed_FromParts`) and resets it once the craft succeeds ("used once"); `AdvanceSummary` mirrors this with dataFirst and dataRest. A T2 anvil sets `m.quality` (the default is 100); a test pins quality 106: first copy 106, second 100.

**Guards:** `Factory.AChestKeepsAnItemsRecordAndOnlyADisassemblerTakesOne`,
`Factory.AMachineMakesComposedCopiesAndConveyorsLeaveRecordsAlone`.

**Refunds keep the record.** Every path in `factory.cpp` that hands a stack or a command item back must copy `.data` into
`ItemOut.data`, or the item returns plain: the layout refund (`ApplyLayout`'s `refund` lambda), the refusal of an item with
data, and the command for an unknown plot or part (kinds 0 and 9, #3471). A stack's `centi` goes back too. Belt-line refunds
carry no record. Guard:
`Factory.ARecordItemRefundedFromAnUnknownMachineKeepsItsRecord`.

**History:** #1498 (conveyors could copy an item with data out of a chest): the item net moved the name and count and
duplicated the record.

**If broken:** records are duplicated or lost (a unique tool becomes two, or a plain one).

**Related trap:** `Inventory::count()` does not see items with data; use `held()` for "is the player carrying it"
(#1462 (a composed tool in the selected slot counts as not carried), incidents.md recurring pattern 3).
