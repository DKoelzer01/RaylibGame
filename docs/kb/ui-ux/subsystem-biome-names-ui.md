---
id: ui-ux.subsystem-biome-names-ui
title: "Where biome and variant names show: the minimap caption, /locate, the trader's place text"
kind: subsystem
area: ui-ux
topics: [ui, hud, biomes]
sources: ["src/space/survival.cpp:Survival_BiomeName", "src/space/survival.cpp:Survival_VariantLabel", "src/space/gameui.cpp", "src/space/locate.cpp:Locate_Find", "src/space/trader.cpp", "#1987"]
paths: [src/space/survival.cpp, src/space/gameui.cpp, src/space/navigation.cpp, src/space/locate.cpp, src/space/trader.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 f2a87f10 coordinator-22
status: draft
---
The player's biome and variant are held in `survival.cpp` (`hereBiome`, `hereVariant`, from `PlanetField::variantAt`).

- **Minimap caption** (`gameui.cpp`, only while `Nav_MinimapShown()`): draws `Survival_VariantLabel` with
  `Survival_BiomeTypeLabel` smaller in parentheses; with no variant, the type alone. Weather shares the type's line, or
  gets its own beside a variant.
- **`Survival_BiomeName()`** joins them ("Birch grove (Forest)", "" off-planet). The caption does not use it; `trader.cpp`
  does, for the place text.
- **Fullscreen map** (`navigation.cpp`): no biome text.
- **`/locate biome:<name>`** (`locate.cpp`) matches a type name, or a variant by key (`forest.birch_grove`) or display name,
  any case (test `Locate.VariantNameLookup`); a variant search uses `PlanetField::nearestVariantDir`. `/tp <feature>` goes
  through the same `Locate_Find`.

The variant table is `resources/data/biomes.txt` (`BiomeVariants()`).
