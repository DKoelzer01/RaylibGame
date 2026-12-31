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
verified: 2026-12-22 24aa82a6 fact-check
status: draft
file: docs/kb/terrain/sites-placement.md
---

Two site layers place content by seed; neither saves placement, only state such as which sites were built and found (structures.cpp builtTiles/foundTiles).

**Surface layer (src/space/structures.cpp).** At most one site per kTile-sized tile at kSiteOdds chance (SiteOf); the set is picked by biome weight (PickSet/Allows) from Sets loaded out of resources/structures/*.st (name/kind/biomes/weight/parts/loot/cache/guard/dungeon/plant lines; "plant <species>" puts a giant tree at the centre through Trees_PlantGiant and skips the ground pad and interior cut, #164). Ring sites (`RingSite`: a camp and a ruin, `kRingNear` to `kRingFar` from the start, no guards) are tried, not guaranteed: after 24 tries the site has `any=false`, so tests must check it. `TileOf` never returns the reserved tile ids (ring `kRingTile`, rift `kRiftTile`, precursor `kPrecursorTile`), so a tile scan must add them itself; `Structures_NearestSite`, `Structures_RevealFragment` and the telescope loop of `DiscoverNear` add ring and rift but not precursor ids (precursor count is 0 today). Rift ends (#3804): RiftPairFor/RiftEnd. Discovery (#164): Discover/DiscoverNear, foundTiles + foundKinds saved, waypoint on find. Queries: Structures_SitesNear fills SiteInfo{at, set, kind, dungeon, distance}; Structures_NearestSite returns only a position and set name. Ruin loot: cache lines in a .st become PartType::RuinCache parts (#2072, src/space/ruincache.h).

**Kinds** (the `kind` line in a `.st`): camp, rift, ruin, wonder, wreck. `PickSet` with no kind leaves out only
"rift" (those come from `RiftPairFor`), so a new kind competes for the ordinary `kSiteOdds` draws.

**Distances.** `SiteOf` places nothing within `kSpawnKeepOut` of the start or of a ring site; `RingSite` picks the
camp and ruin between `kRingNear` and `kRingFar`; `BuildAround` builds only within `kBuildRange` and considers the
ring sites once the player is within `kRingFar + kBuildRange` of the start. So worldgen puts no built site at spawn.

**Two seeds.** Tile and ring sites hash `PlanetField::foliageSeed`; the rift pair (and the precursor sites) use
`terrainSeed()`. A test that wants another rift pair builds a field with another constructor seed; changing
`foliageSeed` returns the cached pair.

Building is staged: `BuildSite` collects the ground cuts and parts into a `BuildJob`; `RunJob` folds the cuts first (on a worker in play), then places parts a few per frame (`PlaceJobs`, `kJobBudgetMs` 1.5 ms) and folds their foundations in one pass once all are down. Forced test builds run it all at once. Surroundings that need ground or parts hook into the job assembly in `BuildSite`.

Wear: a set's `decay` line drops each non-kept part with probability `decay * (0.35 + 1.3 * rise)` (more near the top); `bury` sinks the site. A literal set's parts are fixed by its .st file; a pool set (`plans ruin|camp` line) instead builds a .sp plan or rule-written text (#3159).

**Underground layer (src/engine/undergroundsites.h/.cpp, #1468/#1465).** "This file only places": UndergroundSites_Of per kUndergroundSiteCell cell is a pure function of the seed (Hash with kSalt), anchored on cave-graph passages; UndergroundSites_Chance per depth band (kDepth/DepthBand, src/engine/depthtable.h); era Colony/Native rolled per site, with Native odds rising with depth band. Only Colony sites are built (BuildUnderground -> BuildMineshaft); Native sites are placed but never built ("native: a later step"). Since #3772 slice 1: shallow-band Native sites are shallow ruins - RollShallowRuin sets s.ruin and a loot marker (cacheLocal, cacheKind 0 small / 1 vault); the chamber is built later by #3563 (ruling 2026-12-11, decisions.md "Explore sites").

Unit tests: the RAYLIBGAME_UNIT_TESTS blocks in undergroundsites.cpp and structures.cpp.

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
