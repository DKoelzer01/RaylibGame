---
id: progression.contract-two-tier-scales
title: "Tier scales: tool tiers, component ladder T-numbers and machine voltage tiers"
kind: contract
area: progression
topics: [components, tiers, machines, data]
sources: [src/engine/tools.cpp:kTiers, src/engine/tools.h:ToolTierName, src/engine/composed.cpp, resources/data/machine_tiers.txt, resources/data/materials.txt, docs/notes/decisions.md, "#1614"]
paths: [src/engine/tools.cpp, src/engine/composed.cpp, resources/data/machine_tiers.txt, resources/data/materials.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 37dbf6d2 kb-factcheck-progression1-3893
status: draft
---
"Tier" names unrelated scales; code and cards must not mix their numbers.

**Tool tiers.** `kTiers` in src/engine/tools.cpp is `{ "hands", "stone", "iron", "steel", "titanium" }` (indices 0-4); `ToolTierName` in src/engine/tools.h maps a tier to its name, clamping out-of-range values to the ends. In src/engine/composed.cpp the composed-tool stat sets the tier to 0 for `ToolType::Hands` and otherwise `std::clamp(head->tier, 1, 4)`. Composed weapons and the smith's hammer (tool type `-` in resources/data/composed_classes.txt) are Hands, tier 0; a composed pickaxe, shovel, axe or hoe is tier 1-4, also after a gem's mining tier is added.

**Component ladder tiers (T-numbers).** Alloys follow the ladder's T-numbering, not the tool-tier index: docs/notes/decisions.md rules one alloy per ladder tier (brass T3, solder T4, electrum + invar T5, stainless T6, tungsten steel T7), and the comment above the alloys in resources/data/materials.txt repeats brass (T3 valves, pistons), solder (T4 circuits), electrum.

**Machine voltage tiers.** resources/data/machine_tiers.txt defines five voltage tiers, numbered from 0 in this order: LV, MV, HV, EV, IV.

**Do not** read one scale's number as another's (a T5 alloy is not a tier-5 tool); the assembly ladder stops at HV (see progression.gotcha-component-ladder-stops-at-hv).
