---
id: terrain.ore-veins
title: "Ore vein families: table, cell pick, member"
kind: subsystem
area: terrain
topics: [ores, resources, deposits, worldgen]
sources: [resources/data/ore_families.txt, src/engine/orefamilies.cpp, src/engine/oreveins.cpp:OreVeins_Make, src/engine/oreveins.cpp:OreVeins_PickFamily, src/engine/voxel.cpp:PlanetField::oreKind, "#1467", "#3678"]
paths: [resources/data/ore_families.txt, src/engine/orefamilies.cpp, src/engine/oreveins.cpp, src/engine/oreveins.h, src/engine/voxel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-review-3893
status: draft
---
Ores are placed by vein family, not one by one (#1467). `resources/data/ore_families.txt` lists the families: members
with weights, host rocks, depth band (m under the original surface), biome and region multipliers, rarity, shape and
size.

**Pipeline.** Each 96 m deposit cell (`kVeinCell`) is built on first use and cached per thread: `OreVeins_Make` asks the site lambda in
`voxel.cpp` for a `VeinSite` (rock, biome, region, depth) at the deposit's centre; `OreVeins_PickFamily` drops every
family whose depth band or host rock does not fit, then picks by rarity x biome x region. `OreVeins_Inside` shapes it and
`OreVeins_Member` gives each point one member ore. The host rock is the eligibility switch: in a granite, basalt or
karst province (`Strata_RockProvince`) it is the province's rock, elsewhere the bed rock (`rockTypeAt`).

Gem formations are a second layer through the same code. An ore with no `deposit` and no `pocket` share in `ores.txt`
appears only through a family, a gem formation or special code (`terrain.contract-ore-kinds`).

**CPU only:** ores do not carve, so there is no GPU twin (geodes do carve). Moons use `moonOreKind` instead.

**Consumers:** `depositFamilyAt`, `depositNear`, the scanner's family odds (`OreVeins_Odds`, `suit.cpp`), drills
(`progression.drills-deposits-caches`). Tests: `OreFamilies.*` (orefamilies.cpp), `OreVeins.*` (oreveins.cpp).
