---
id: terrain.contract-ore-kinds
title: Ore kinds are ores.txt row indices; match by OreDef.id at runtime, never by index
kind: contract
area: terrain
areas: [terrain, lighting, progression]
topics: [ores, resources, items]
sources: [src/engine/ores.h:OreDef, src/engine/voxel.cpp:PlanetField::oreKind, "#1466", "#1474"]
paths: [src/engine/ores.h, src/engine/voxel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 da2dbf0b kb-cards
status: draft
---
An ore kind is its row index in `resources/data/ores.txt`, loaded once on first use (#1466). `OreDef` (src/engine/ores.h:OreDef) carries `id` ("iron", ...) and `item` ("iron_ore", ...) plus `colour`, `pattern`, `minDepth` (default 4 m), the `deposit`/`pocket` shares, `roll` (the deposit roll's order) and `yield` (the factor on the items 1 m^3 of it gives when mined, #1474). `Ores_Count()` and `Ores_Get(int kind)` give the table; `kOresMax` = 64 is the shader's table size.

**The promise:** code that needs a specific kind scans `Ores_Count()` and compares `Ores_Get(i)->id` (or `->item`) at runtime. Row order can change with the data file, so a hardcoded index breaks silently. Precedent: `PlanetField::oreKind`'s crystal-cave branch loops `Ores_Count()` comparing `->item == "quartz"` / `"amethyst"` (src/engine/voxel.cpp:PlanetField::oreKind).

**Related APIs** (src/engine/voxel.h):
- `PlanetField::oreKind(p, depth)` returns -1 on a moon or when `depth` < `kDepth.oreMin`; otherwise it checks the vein deposits of a 96 m cell, then gem formations, then crystal caves, then scattered pockets via `Ores_PocketKind`.
- `PlanetField::depositNear(p, reach)` returns only the MAIN kind of the nearest deposit within `reach` m.
- `PlanetField::OreKindName(int)` returns the item name, nullptr outside the table.

Do not hardcode a kind index; do not assume rows stay in data-file order.
