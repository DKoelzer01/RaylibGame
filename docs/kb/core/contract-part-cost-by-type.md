---
id: core.contract-part-cost-by-type
title: PartCostCount and PartCostItem see only the PartType, not Part::material
kind: contract
area: core
topics: [parts, plots, costs]
sources: ["src/engine/plots.h:PartCostCount", "src/engine/plots.h:PartItem", "src/engine/plots.cpp:PartItem"]
paths: [src/engine/plots.h, src/engine/plots.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 e832bc73 kb-review
status: draft
---
`int PartCostCount(PartType t)` and `const char* PartCostItem(PartType t)` (src/engine/plots.h) take the type only. Only
`PartItem(const Part&)` sees `p.material`. So a part type whose item depends on its material index must be resolved
inside `PartItem`, as multiblock parts are (`Multiblock_PartItem(type, material)`); a per-entry COUNT cannot be expressed
in `PartCostCount` at all and stays at its default 1 unless the signature changes. Callers that charge or refund (build
tool, blueprint, inventory, host server) must go through `PartItem` for such parts.
