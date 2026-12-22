---
id: terrain.sites-placement
title: "Site placement: the surface site layer (structures.cpp) and the underground site layer (undergroundsites.cpp)"
kind: subsystem
area: terrain
topics: [sites, worldgen, exploration, ruin]
sources: [src/space/structures.cpp, src/engine/undergroundsites.cpp, src/engine/depthtable.h, "#3772", "#1468", src/space/structures.cpp:TileOf, src/space/structures.cpp:LoadSet, src/space/structures.cpp:TypeNamed, src/space/structures.cpp:PickSet, "#164", "#3822"]
paths: [src/space/structures.cpp, src/space/structures.h, src/engine/undergroundsites.cpp, src/engine/undergroundsites.h, src/engine/depthtable.h, resources/structures]
confidence: code-verified
verified: fb8fb595
status: draft
file: docs/kb/terrain/sites-placement.md
---

Two site layers place content by seed; neither serializes placement - only built/found state is saved (structures.cpp builtTiles/foundTiles).

**Surface layer (src/space/structures.cpp).** One site per kTile-sized tile at kSiteOdds chance (SiteOf); the set is picked by biome weight (PickSet/Allows) from Sets loaded out of resources/structures/*.st (name/kind/biomes/weight/parts/loot/cache/guard/dungeon lines). Ring sites near the start are guaranteed (RingSite: camp and ruin kinds). Rift ends (#3804): RiftPairFor/RiftEnd. Discovery (#164): Discover/DiscoverNear, foundTiles + foundKinds saved, waypoint on find. Queries: Structures_SitesNear/Structures_NearestSite return SiteInfo{at, distance, dungeon, kind, set}. Ruin loot: cache lines in a .st become PartType::RuinCache parts (#2072, src/space/ruincache.h).

**Underground layer (src/engine/undergroundsites.h/.cpp, #1468/#1465).** "This file only places": UndergroundSites_Of per kUndergroundSiteCell cell is a pure function of the seed (Hash with kSalt), anchored on cave-graph passages; UndergroundSites_Chance per depth band (kDepth/DepthBand, src/engine/depthtable.h); era Colony/Native rolled per band. Only Colony sites are built (BuildUnderground -> BuildMineshaft); Native sites are placed but never built ("native: a later step"). Since #3772 slice 1: shallow-band Native sites are shallow ruins - RollShallowRuin sets s.ruin and a loot marker (cacheLocal, cacheKind 0 small / 1 vault); the chamber is built later by #3563 (ruling 2026-12-11, decisions.md "Explore sites").

Tests: the RAYLIBGAME_UNIT_TESTS block in undergroundsites.cpp.

**Tile ids** (`TileOf`): `face << 48 | i << 24 | j`, so faces 0-5 fill everything below `6 << 48`, `5 << 48` included.
Reserved ranges sit above: `kRiftTile` (6), `kRingTile` (7), `kPrecursorTile` (8 << 48); `kUnderTile` (1 << 63) marks
underground cells.

**Adding a set changes existing worlds.** Sets load sorted by file name, placement is re-derived from the seed and
`PickSet` draws by weight over the loaded list, so a new `.st` can change which surface set a not-yet-built tile gets.
This holds wherever its name sorts (the total weight changes). It is not a save-format change.

**What a .st can say** (`LoadSet`): name, kind, weight, bury, decay, plans, biomes, part, cache, fill, walls, clear,
dungeon, theme, room, guard, carve, loot. No plant, water, steam or particle command; a site that needs one needs a new
command. Part names resolve through the fixed table in `TypeNamed`; a line with an unknown name is skipped silently, so
a new `PartType` for sets needs an entry there.
