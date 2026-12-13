---
id: core.gotcha-part-item-is-block-exclusion
title: A part costed in a Resource must be in PartItemIsBlock's exclusion or the Resource becomes a Block
kind: gotcha
area: core
topics: [parts, items, economy]
sources: ["src/engine/inventory.cpp:PartItemIsBlock", "src/engine/plots.cpp", "#822", "#3727"]
paths: [src/engine/inventory.cpp, src/engine/plots.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 9d5cc0dc kb-core-infra-cards-3893c
status: draft
---
The default `PartCostItem` for a caseless part is "stone_brick" (src/engine/plots.cpp). At item-DB load, the load path promotes a Resource to a Block when some part costs it as a material, unless the part is in `PartItemIsBlock`'s exclusion list (src/engine/inventory.cpp). So a player-built piece costed in a build material (ValleyRoof, #3727) must be listed in the exclusion: otherwise the build material becomes a Block, the unit test ItemDBPartCost.BuildMaterialStaysResource fails, and the half-item chisel refund truncates to zero. Shapes are excluded via `!IsShape`; machines cost their own item. Check the exclusion list when adding a part costed in a Resource.
