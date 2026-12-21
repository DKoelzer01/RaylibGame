---
id: progression.contract-two-tier-scales
title: "Two tier scales: the component ladder and the machine voltage tiers"
kind: contract
area: progression
topics: [components, tiers, machines, data]
sources: [src/engine/tools.cpp:kTiers, src/engine/tools.h:ToolTierName, src/engine/composed.cpp, resources/data/machine_tiers.txt, resources/data/materials.txt, docs/notes/decisions.md, "#1614"]
paths: [src/engine/tools.cpp, src/engine/composed.cpp, resources/data/machine_tiers.txt, resources/data/materials.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-14 a8ebbd2c kb-two-tier-scales-fix-3893
status: draft
---
The progression has two independent tier scales; code and cards must not mix them.

**Component ladder tiers.** `kTiers` in src/engine/tools.cpp is `{ "hands", "stone", "iron", "steel", "titanium" }` (indices 0-4); `ToolTierName` in src/engine/tools.h maps a tier to its name, clamping out-of-range values to the ends. In src/engine/composed.cpp the composed-tool stat sets the tier to 0 for `ToolType::Hands` and otherwise `std::clamp(head->tier, 1, 4)`: a composed tool is never Hands and never above titanium. Alloys follow the ladder's T-numbering, not the component index: docs/notes/decisions.md rules one alloy per ladder tier (brass T3, solder T4, electrum + invar T5, stainless T6, tungsten steel T7), and the comment above the alloys in resources/data/materials.txt repeats brass (T3 valves, pistons), solder (T4 circuits), electrum.

**Machine voltage tiers.** resources/data/machine_tiers.txt defines five voltage tiers, numbered from 0 in this order: LV, MV, HV, EV, IV.

**Do not** read a machine voltage tier as a component tier or vice versa; the assembly ladder stops at HV (see progression.gotcha-component-ladder-stops-at-hv).
