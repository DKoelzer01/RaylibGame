---
id: terrain.sites-placement
title: "Site placement: the surface site layer (structures.cpp) and the underground site layer (undergroundsites.cpp)"
kind: subsystem
area: terrain
topics: [sites, worldgen, exploration, ruin]
sources: [src/space/structures.cpp, src/engine/undergroundsites.cpp, src/engine/depthtable.h, "#3772", "#1468", src/space/structures.cpp:RiftPairFor, src/space/structures.cpp:SiteOf]
paths: [src/space/structures.cpp, src/space/structures.h, src/engine/undergroundsites.cpp, src/engine/undergroundsites.h, src/engine/depthtable.h]
confidence: code-verified
supersedes: []
verified: fb8fb595
status: draft
file: docs/kb/terrain/sites-placement.md
---

Two site layers place content by seed; neither serializes placement - only built/found state is saved (structures.cpp builtTiles/foundTiles).

**Surface layer (src/space/structures.cpp).** One site per kTile-sized tile at kSiteOdds chance (SiteOf); the set is picked by biome weight (PickSet/Allows) from Sets loaded out of resources/structures/*.st (name/kind/biomes/weight/parts/loot/cache/guard/dungeon lines). Ring sites near the start are guaranteed (RingSite: camp and ruin kinds). Rift ends (#3804): RiftPairFor/RiftEnd. Discovery (#164): Discover/DiscoverNear, foundTiles + foundKinds saved, waypoint on find. Queries: Structures_SitesNear/Structures_NearestSite return SiteInfo{at, distance, dungeon, kind, set}. Ruin loot: cache lines in a .st become PartType::RuinCache parts (#2072, src/space/ruincache.h).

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
