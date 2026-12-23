---
id: lighting.composed-assembly
title: "Composed_Assemble: slot counts, optional binding and virtual part ids"
kind: subsystem
area: lighting
topics: [items, crafting, tools, weapons]
sources: [src/engine/composed.cpp:Composed_Assemble, src/engine/composed.h:AssemblySlots, resources/data/assembly_slots.txt, src/space/assemblywin.cpp:AssemblyWin_Options, resources/data/recipes.txt, "#1723"]
paths: [src/engine/composed.cpp, src/engine/composed.h, resources/data/assembly_slots.txt, src/space/assemblywin.cpp, resources/data/recipes.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 83a98d1e kb-review-3893
status: draft
---
`Composed_Assemble(cls, AssemblySlots{head, handle, binding}, inv, out, why)` reads the class row in `assembly_slots.txt` (`class | head part | head count | handle count | binding count`); e.g. a sword takes 2 blades and no binding slot. Armour classes are refused.

- Head `<material>_<head part>` and handle `<material>_handle`, material a `part_materials.txt` row, so `steel_rod` never fits as a handle. No head fails `NoHead`; an empty handle fails `NotEnough`.
- Binding is optional: empty succeeds, consumes nothing and the record takes the default for the head (bronze: leather; tier 3+: iron; else fibre). A non-empty one consumes the class's binding count, and is `WrongPart` when that count is 0 (knife, sword, greatsword, spear, mace).
- `mods` must be empty. Forged heads are taken first; plain heads count as quality 100. One empty grid cell is needed (`NoRoom`).
- `wood_handle`, `leather_binding` and the like have no items.txt row: `inv.add` still stores them (tests do), but `AssemblyWin_Options` lists only ids in `itemDB`.

Titanium tools are still plain recipes using `steel_rod` (recipes.txt): do not remove those lines before a rod-handle path exists.
