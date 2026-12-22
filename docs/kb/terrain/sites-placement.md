---
id: terrain.sites-placement
title: "Site placement: the surface site layer (structures.cpp) and the underground site layer (undergroundsites.cpp)"
kind: subsystem
area: terrain
topics: [sites, worldgen, exploration, ruin]
sources: [src/space/structures.cpp, src/engine/undergroundsites.cpp, src/engine/depthtable.h, "#3772", "#1468", src/space/structures.cpp:RiftPairFor, src/space/structures.cpp:SiteOf, src/space/structures.cpp:StartOf, "#3859", src/space/structures.cpp:TileOf, src/space/structures.cpp:LoadSet, src/space/structures.cpp:TypeNamed, src/space/structures.cpp:PickSet, "#164", "#3822"]
paths: [src/space/structures.cpp, src/space/structures.h, src/engine/undergroundsites.cpp, src/engine/undergroundsites.h, src/engine/depthtable.h, resources/structures]
confidence: code-verified
supersedes: []
verified: fb8fb595
status: draft
file: docs/kb/terrain/sites-placement.md
---

Two site layers place content by seed; neither serializes placement - only built/found state is saved (structures.cpp builtTiles/foundTiles).

**Surface layer (src/space/structures.cpp).** One site per kTile-sized tile at kSiteOdds chance (SiteOf); the set is picked by biome weight (PickSet/Allows) from Sets loaded out of resources/structures/*.st (name/kind/biomes/weight/parts/loot/cache/guard/dungeon lines). RingSite tries a camp and a ruin near the start (none where no spot suits). Rift ends (#3804): RiftPairFor/RiftEnd. Discovery (#164): Discover/DiscoverNear, foundTiles + foundKinds saved, waypoint on find. Queries: Structures_SitesNear/Structures_NearestSite return SiteInfo{at, distance, dungeon, kind, set}. Ruin loot: cache lines in a .st become PartType::RuinCache parts (#2072, src/space/ruincache.h).

**Kinds** (the `kind` line in a `.st`): camp, rift, ruin, wonder, wreck. `PickSet` with no kind leaves out only
"rift" (those come from `RiftPairFor`), so a new kind competes for the ordinary `kSiteOdds` draws.

**Distances.** `SiteOf` places nothing within `kSpawnKeepOut` of the start or of a ring site; `RingSite` picks the
camp and ruin between `kRingNear` and `kRingFar`; `BuildAround` builds only within `kBuildRange` and considers the
ring sites once the player is within `kRingFar + kBuildRange` of the start. So worldgen puts no built site at spawn.

**Two seeds.** Tile and ring sites hash `PlanetField::foliageSeed`; the rift pair (and the precursor sites) use
`terrainSeed()`. A test that wants another rift pair builds a field with another constructor seed; changing
`foliageSeed` returns the cached pair.

**Underground layer (src/engine/undergroundsites.h/.cpp, #1468/#1465).** "This file only places": UndergroundSites_Of per kUndergroundSiteCell cell is a pure function of the seed (Hash with kSalt), anchored on cave-graph passages; UndergroundSites_Chance per depth band (kDepth/DepthBand, src/engine/depthtable.h); era Colony/Native rolled per band. Only Colony sites are built (BuildUnderground -> BuildMineshaft); Native sites are placed but never built ("native: a later step"). Since #3772 slice 1: shallow-band Native sites are shallow ruins - RollShallowRuin sets s.ruin and a loot marker (cacheLocal, cacheKind 0 small / 1 vault); the chamber is built later by #3563 (ruling 2026-12-11, decisions.md "Explore sites").

Tests: the RAYLIBGAME_UNIT_TESTS block in undergroundsites.cpp.

**Tile ids** (`TileOf`): `face << 48 | i << 24 | j`, so faces 0-5 fill everything below `6 << 48`, `5 << 48` included.
Reserved ranges sit above: `kRiftTile` (6), `kRingTile` (7), `kPrecursorTile` (8 << 48); `kUnderTile` (1 << 63) marks
underground cells. `SiteOf` dispatches the reserved ranges before the per-tile hash. A new seed-derived site kind
follows `RiftPairFor`: pure in `PlanetField::terrainSeed()` and the start (not `foliageSeed`), cached, with its own range if `SiteOf` must reach it.

**Trap: `StartOf` is cached for the life of the process**, keyed by (body seed, `foliageSeed`), and `Structures_Reset`
does not clear it, while `findSpawnDir` reads `RAYLIBGAME_SPAWN_SCORE` on every call. A test that pins its start under
`RAYLIBGAME_SPAWN_SCORE=0` must pass `start` in (`Structures_RepairRift`, `Structures_InteractRift` take it) or use a
key no unpinned test uses (#3859).

**Adding a set changes existing worlds.** Sets load sorted by file name, placement is re-derived from the seed and
`PickSet` draws by weight over the loaded list, so a new `.st` can change which surface set a not-yet-built tile gets.
This holds wherever its name sorts (the total weight changes). It is not a save-format change.

**What a .st can say** (`LoadSet`): name, kind, weight, bury, decay, plans, biomes, part, cache, fill, walls, clear,
dungeon, theme, room, guard, carve, loot. No plant, water, steam or particle command; a site that needs one needs a new
command. Part names resolve through the fixed table in `TypeNamed`; a line with an unknown name is skipped silently, so
a new `PartType` for sets needs an entry there.
