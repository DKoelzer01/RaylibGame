---
id: core.gotcha-part-type-silent-defaults
title: A new part type compiles with silent fallbacks - only kPartSaveNames fails the build
kind: gotcha
area: core
topics: [parts, plots, checklist]
sources: ["src/engine/plots.cpp:kPartSaveNames", "src/engine/plots.cpp:PartName", "src/engine/plots.cpp:PartCells", "core.recipe-new-part-type"]
paths: [src/engine/plots.cpp, src/engine/plots.h]
confidence: code-verified
supersedes: []
verified: 2026-12-10 e832bc73 kb-review
status: draft
---
Appending a `PartType` before `Count` breaks the build only through `kPartSaveNames`' `static_assert` (add the save name in
the same change). Every other switch has a default, so the new type runs with fallbacks: `PartName` returns "?", and
`PartCells` hits `default: break;` and yields ZERO cells (verified); per the proposal also `PartCostCount` 1 and
`PartCostItem` "stone_brick", colour concrete, and the surface pattern machine (unverified on staging). Check: a multi-cell
part keeps the cost of 1 until you add its case, a non-shape part draws with the machine pattern until it has one, and a
new shape part must be added to `IsShape` and `kShapes` or it cannot be built from a material
(`core.gotcha-part-range-predicates`). Walk `core.recipe-new-part-type` for the rest.
