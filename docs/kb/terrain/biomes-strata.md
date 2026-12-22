---
id: terrain.biomes-strata
title: Biomes, variants, rock strata and materials
kind: subsystem
area: terrain
topics: [biomes, strata, materials, worldgen]
sources: [src/engine/voxel.h:Biome, src/engine/voxel.h:VoxelMaterial, src/engine/voxel.h:PlanetField, src/engine/biomevariants.h:BiomeVariantDef, src/engine/strata.h, "#1964", "#1990", "#2064", "#2517", "#480", src/engine/voxel.cpp:PlanetField::materialSkyHinted, src/engine/strata.cpp:Strata_BedAt]
paths: [src/engine/voxel.h, src/engine/voxel.cpp, src/engine/biomevariants.h, src/engine/strata.h, src/engine/strata.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 59939ba6 kb-cards-water-terrain-3893b
status: reviewed
---
**Biomes.** `enum class Biome`: Ocean 0, Jungle, Savanna, Desert, Badlands, Forest, Meadow, Swamp, Taiga, Tundra,
Alpine, Polar (12). `PlanetField::biomeAt` / `biomeOf` choose from `climateAt` (temperature, moisture) and elevation;
`biomeShape` reshapes the ground per biome (swamps are pulled to a low floor; since bake version 37 that floor is in
the bake's input, #2524).

**Variants** (#1964): each biome type has variants (`BiomeVariantDef`: key, name, type, weight, elevation /
temperature / moisture gates, flora, tints, `bake` multipliers, and the fog pair: `fogColor[3]` - key `fog`, three
linear values 0..1, default -1 = not given - and `fogDensity` - key `fogDensity`, one multiplier 0..4 (#3713)).
`PlanetField::variantAt` picks one. The frame fog reads the pair in `ApplyBiomeHaze` (scene.cpp; unit test suite
`BiomeFog`, `DefaultsKeepTheFrameFogAndKeysBlend`); frame-fog side: `lighting.frame-fog`. Variants are
CPU only: they are not in `gpuNoiseParams`, so they must not change base density except through the bake. The bake
reads per-variant multipliers (`BiomeVariantTable::BakeMul`: k, talus, creep, glacial, ponds). The table is parsed by
`BiomeVariants_Parse`; unit test `BiomeVariants.ShippedFileLoads`.

**Looking a variant up under a position.** The recipe src/space/survival.cpp's `AirTemperature` uses: `player.nearest` (a `Planetoid*`); then `dynamic_cast<const PlanetField*>(p->field.get())` - skip when null or `pf->moon`; the cast matters because `NearestPlanetoid` (src/engine/world.cpp) ranks a `flat` body first (its distance is a large negative, "terrain is always under you") and skips only vehicles, so `player.nearest` need not be a round planet; then `p->toLocalOf(player.position, world.renderOrigin)` for the body-local vector, divided by its length for `up`; `pf->variantAt(up, pf->elevation(up))` gives the variant id, which is -1 when none: index `BiomeVariants().defs` only when it is `>= 0` (`AirTemperature` falls back to `pf->biomeAt`).

**Strata** (`src/engine/strata.h`): `RockType` (Soft 0, Granite, Basalt, Sandstone, Limestone, Marble).
`Strata_Column(s, continent, seed)` gives a column (province, beds, per-rock multipliers, caprock);
`Strata_RockAt` / `Strata_RockAtDepth` name the rock at a height or depth; `Strata_Hardness` and
`Strata_Erodibility` feed the bake and the river valley walls. Underground the rock is a 3D field
(`PlanetField::rockTypeAt`, #2517). `Strata_BedAt(col, h, seed)` takes `h`, and returns `thick`, in the bake's simulation height units (metres /
height scale, `PlanetField::strataHeightScale()`): a bed's base in metres is `(h - frac * thick) * scale`, and
`h += (1 - frac) * thick` steps to the next bed's base. `bakeStrataColumn(dir, h0)` is the bake-free estimate the bake itself uses: it must
never call `elevation()`.

**Materials.** `enum class VoxelMaterial : uint8_t`, 25 values: Rock 0, Regolith 1, Ice 2, Ore 3, Sand 4, Gravel 5,
Grass 6, Snow 7, then Clay 8 ... NitreCrust 24. Ids 0-7 are mesh weights; later ids use the per-chunk palette (up to
16 per chunk, #480). ManaField (20) is translucent and exists only through edits. Looks come from
`terrain_materials.txt` (unit test `TerrainMaterial.ShippedTableLoadsWithARowPerMaterial`).

**Clay** (`voxel.cpp:PlanetField::materialSkyHinted`): river beds under the bed skin and slow waterlines, deeper
lake and pond beds, swamp mudflats and under swamp turf, and rare small pockets in grassland dirt.

Ore, deposits and gems are queries on a 96 m grid (CPU-only material); geodes and crystal caves carve, so they need
CPU/GPU parity (`terrain.decisions-worldgen`).

What not to do: do not renumber `VoxelMaterial`: append (placed materials are stored by id in region files and
palettes; the same rule as part types in CLAUDE.md). `Biome` has no ruling and its ids were not traced into saves:
append there too, and ask before reordering. `strataColumn`
has three readers that must agree (#1990): change them together.
