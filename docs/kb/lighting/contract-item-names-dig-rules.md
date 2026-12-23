---
id: lighting.contract-item-names-dig-rules
title: Item names, VoxelMaterial values and tool dig rules
kind: contract
area: lighting
areas: [lighting, terrain]
topics: [items, terrain, tools]
sources: [src/engine/voxel.h:VoxelMaterial, src/engine/tools.cpp:DigRuleFor, src/engine/terraintool.h, resources/data/terrain_materials.txt, src/engine/terraintool.cpp:TerrainTool_DigAt]
paths: [src/engine/voxel.h, src/engine/tools.h, src/engine/tools.cpp, src/engine/terraintool.h, src/engine/inventory.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
`VoxelMaterial` (voxel.h, uint8): Rock 0, Regolith 1, Ice 2, Ore 3, Sand 4, Gravel 5, Grass 6, Snow 7, Clay 8, Granite 9, Basalt 10, Sandstone 11, Limestone 12, Marble 13, then river beds, ash, lava, mana field, mycelium and crusts up to 24 (read the enum before assuming a count). `ISO_LEVEL` = 0.5. The `any_stone` item expands to stone, granite, basalt, sandstone, limestone, marble (inventory.cpp). Terrain material item names (`terrain_materials.txt`) include stone, dirt, sand, gravel, clay, granite, basalt, sandstone, limestone, marble.

**Dig rules are public:** `ToolOf(terrainTool.heldTool)` gives a `ToolSpec`; `DigRuleFor(tool, material, item).can` (item may be nullptr). `TerrainTool_StrokeRate()` = strokes per second; `TerrainTool_DigAt(body, localPos)` mines one item per call with the held tool's rules. The held tool is the `terrainTool.heldTool` string plus `inventory.preferred` cell; `inventory.held(id)` is a possession count, NOT the held tool. `player.walkSpeed` is a float, default 6.0.

**Scenario trap:** rock and ore need a pickaxe of the material's tier, so `TerrainTool_DigAt` with the default empty hand
returns false and the inventory does not rise. Give the player a pickaxe or set `terrainTool.terraform = true` for the
step. A moon's `Rock` yields `anorthite`.
