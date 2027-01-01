---
id: progression.tiered-machines
title: Tiered machines, overclocking and disassembly
kind: subsystem
area: progression
topics: [factory, tiers, machines, disassembly]
sources: [src/engine/machinetiers.h, resources/data/machine_tiers.txt, resources/data/machine_tier_recipes.txt, src/engine/disassembly.h, resources/data/disassembly.txt, "#1427", "decisions.md 2026-11-19", src/engine/factory.cpp:DisassembleStep, src/engine/disassembly.cpp:Disassembly_Build, src/engine/inventory.cpp:ItemDB::loadExtraText, "#3489"]
paths: [src/engine/machinetiers.cpp, src/engine/machinetiers.h, src/engine/disassembly.cpp, resources/data/machine_tiers.txt, resources/data/disassembly.txt, src/engine/factory.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 ce0e85ca kb-batch-11
status: reviewed
---
**Tiers** (`resources/data/machine_tiers.txt`): `tier | name | volts | colour`, numbered from 0 in file order: LV 32 V,
MV 128 V, HV 512 V, EV 2048 V, IV 8192 V.

**Variants.** A `machine | first tier | variant tiers` line makes a family (macerator, furnace, ore_washer, centrifuge,
lv_assembler, compressor, cutter: LV MV HV; electrolyzer, chemical_reactor: MV HV). A variant is the **same part type**;
its step above the first tier is stored in `Part::material`. Its item is `<item>_<tier>` unless named
(`MV:mv_assembler`). Each variant has its own recipe in `machine_tier_recipes.txt`.

Variant item rows are generated (`MachineTiers_ItemsText`), so do not hand-write them: a row with the same id in
`items.txt` wins and the generated one is skipped. The machinetiers unit test pins the total variant count (16); a new
family line updates it.

**Overclock** (`overclock | 2 | 4 | 0`): a recipe's tier is the 6th column of `machine_recipes.txt` (default: the
machine's first tier). A machine runs recipes of its tier and below. Per tier step below: time / 2, EU per tick x 4, no
cap. `MachineTiers_Steps(machineTier, recipeTier)` returns -1 when the recipe is above the machine (refused);
`MachineTiers_Ticks` never goes under 1 tick. Test:
`Factory.AHigherTierMachineOverclocksALowerRecipeAndALowerOneRefusesAHigherRecipe`.

**Successors** (`successor | millstone | macerator`): steam and rotation machines stay; screens and Help name the LV
machine that takes over.

**Disassembly.** An assembler set to Disassemble (`Factory::SetMode`) takes an item apart: a made item gives its first
hand or assembler recipe's direct inputs; a composed tool gives its parts' raw materials. Yield by the item's tier
against the assembler's (`yield | 0 | 1 | 10 | 50 | 75 | 100`): 3+ above 0%, 2 above 1%, 1 above 10%, same 50%, 1 below
75%, 2+ below 100%. Raw inputs come back as fractions carried in the machine; components are a chance per unit. Apart
from chests, only it and the anvil (a composed copy) accept an item with data.

**In unit tests,** `Disassembly_Build` loads the shipped `disassembly.txt` by itself, so its exclusions apply to a
hand-built recipe list too: a `_pack` item is never taken apart.

**The job follows the item.** A disassembly job belongs to the item id and record in its slot: if either changes (a belt
swap), it restarts on the new item (`DisassembleStep`). The save keeps only the slot and progress; ticks and EU are
recomputed after a load, and the loaded job adopts the slot's current item. Tests:
`Factory.DisassemblyJobRestartsWhenTheSlotsItemChanges`, `Factory.DisassemblyJobRestartsWhenTheSlotsItemRecordChanges` (#3489).

**Do not** add a new part type for a tier: add a variant line. Scenarios: `factory/tiers-ui`, `factory/disassembly`.
