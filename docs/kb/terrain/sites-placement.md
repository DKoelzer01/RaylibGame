---
id: terrain.sites-placement
title: "Site placement: the surface site layer (structures.cpp) and the underground site layer (undergroundsites.cpp)"
kind: subsystem
area: terrain
topics: [sites, worldgen, exploration, ruin]
sources: [src/space/structures.cpp, src/engine/undergroundsites.cpp, src/engine/depthtable.h, "#3772", "#1468"]
paths: [src/space/structures.cpp, src/space/structures.h, src/engine/undergroundsites.cpp, src/engine/undergroundsites.h, src/engine/depthtable.h]
confidence: code-verified
supersedes: []
verified: fb8fb595
status: draft
file: docs/kb/terrain/sites-placement.md
---

Two site layers place content by seed; neither serializes placement - only built/found state is saved (structures.cpp builtTiles/foundTiles).

**Surface layer (src/space/structures.cpp).** One site per kTile-sized tile at kSiteOdds chance (SiteOf); the set is picked by biome weight (PickSet/Allows) from Sets loaded out of resources/structures/*.st (name/kind/biomes/weight/parts/loot/cache/guard/dungeon lines). Ring sites (`RingSite`: a camp and a ruin, `kRingNear` to `kRingFar` from the start, no guards) are tried, not guaranteed: after 24 tries the site has `any=false`, so tests must check it. `TileOf` never returns the reserved tile ids (ring `kRingTile`, rift `kRiftTile`, precursor `kPrecursorTile`), so a tile scan must add them itself; `Structures_NearestSite`, `Structures_RevealFragment` and the telescope loop of `DiscoverNear` add ring and rift but not precursor ids (precursor count is 0 today). Rift ends (#3804): RiftPairFor/RiftEnd. Discovery (#164): Discover/DiscoverNear, foundTiles + foundKinds saved, waypoint on find. Queries: Structures_SitesNear/Structures_NearestSite return SiteInfo{at, distance, dungeon, kind, set}. Ruin loot: cache lines in a .st become PartType::RuinCache parts (#2072, src/space/ruincache.h).

Building is staged: `BuildSite` collects the ground cuts and parts into a `BuildJob`; `RunJob` folds the cuts first (on a worker in play), then places parts a few per frame (`PlaceJobs`, `kJobBudgetMs` 1.5 ms) and folds their foundations in one pass once all are down. Forced test builds run it all at once. Surroundings that need ground or parts hook into the job assembly in `BuildSite`.

Wear: a set's `decay` line drops each non-kept part with probability `decay * (0.35 + 1.3 * rise)` (more near the top); `bury` sinks the site. Parts and size are fixed per .st file: there is no size or storey knob.

**Underground layer (src/engine/undergroundsites.h/.cpp, #1468/#1465).** "This file only places": UndergroundSites_Of per kUndergroundSiteCell cell is a pure function of the seed (Hash with kSalt), anchored on cave-graph passages; UndergroundSites_Chance per depth band (kDepth/DepthBand, src/engine/depthtable.h); era Colony/Native rolled per band. Only Colony sites are built (BuildUnderground -> BuildMineshaft); Native sites are placed but never built ("native: a later step"). Since #3772 slice 1: shallow-band Native sites are shallow ruins - RollShallowRuin sets s.ruin and a loot marker (cacheLocal, cacheKind 0 small / 1 vault); the chamber is built later by #3563 (ruling 2026-12-11, decisions.md "Explore sites").

Tests: the RAYLIBGAME_UNIT_TESTS block in undergroundsites.cpp.
