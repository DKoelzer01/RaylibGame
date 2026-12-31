---
id: terrain.contract-plant-queries
title: "Plants: body-local positions for plantsNear, and what TerrainTool_PlantDrops drops"
kind: contract
area: terrain
topics: [plants, trees, coordinates]
sources: ["src/engine/trees.h:Plant", "src/engine/trees.cpp:TreeSystem::plantsNear", "src/engine/terraintool.cpp:TerrainTool_PlantDrops", "src/engine/world.cpp:Planetoid::toLocalOf", "src/engine/terraintool.cpp:TEST(PlantDrops, FelledWildTreeDropsExactlyOneSapling)", src/engine/treeplants.h:PlantedTree, src/engine/trees.cpp:PlantedNearStored]
paths: [src/engine/trees.h, src/engine/trees.cpp, src/engine/terraintool.cpp, src/engine/world.cpp, src/engine/treeplants.h]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
`Plant::base` is body-local metres (not render space, not world-absolute). `TreeSystem::plantsNear(Vector3 local, range, out)`
and `nearestPlant(...)` compare it directly with the query point, so that point must be body-local float:
`Planetoid::toLocalOf(worldAbs, renderOrigin)` or `Planetoid::toLocal(DVec3)` give it. Mixing it with an absolute or
render-space point (distances, compass directions) is wrong on a spinning planet: convert both into body space first (double
`toLocalD` when precision matters). The tree system is `Planetoid::trees` (unique_ptr).
`TerrainTool_PlantDrops(body, plant)` (terraintool.cpp) decides drops: a tree drops its species log (`WoodSpeciesInfo(
SpeciesOfVariant(variant)).log`, e.g. oak_log) and one sapling, plus rubber in the jungle and
from a share of trees in variants with a `rubber` percent (#2012); a stone node drops stone; a bush drops fibre (some also
berries, seeds or bitterroot), but in desert or badlands it drops only cactus.
Playtest automation must gather by real input: hold `Act::Primary` through `gFakeHeld` with `gScenarioInput = true`;
`TerrainTool_HarvestNearest` cheats and is not for it.

**Unit-testing `TerrainTool_PlantDrops`** needs no worldgen: a `Planetoid` over `std::make_shared<EmptyField>(1.0f)`, a
`Plant` with a zero `base`, and `UnitTest::EnsureItemDB()`. The field is not a `PlanetField`, so the biome stays Forest.
Pattern: `TEST(PlantDrops, FelledWildTreeDropsExactlyOneSapling)` (terraintool.cpp): a medium oak gives 3 logs and 1
sapling.

A stored planted tree (`PlantedTree`, treeplants.h) is `{id, variant, plantedAt}` with no position. The direction
comes from the id (`PlantedDir`, trees.cpp); spacing checks against stored trees go through `PlantedNearStored`.
