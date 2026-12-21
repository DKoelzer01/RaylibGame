---
id: terrain.precursor-ruins
title: "Precursor ruin placement (#3822): the per-body count, the reserved tile range, the pool set, the sentinels"
kind: subsystem
area: terrain
topics: [worldgen, sites, ruin, exploration, precursor]
sources: [src/space/structures.cpp:PrecursorRuinSites, src/space/structures.cpp:PrecursorCount, resources/structures/planned_ruin.st, resources/data/creatures.txt, "#3822", "#3159", "#3563", "decisions.md Explore sites"]
paths: [src/space/structures.cpp, resources/data/worlds, resources/structures/planned_ruin.st, resources/data/creatures.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-21 5975b775 precursor-kb-card-3822
status: draft
file: docs/kb/terrain/precursor-ruins.md
---

Precursor ruins (#3822) are endgame salvage sites placed by the surface site layer: read terrain.sites-placement
first, the mechanism below is that layer's; this card adds only the precursor specifics.

**Count and placement (src/space/structures.cpp).** The per-body count belongs in the world-file key `precursors=N`
(default 0) in resources/data/worlds/<name>.txt; no world-file parse exists yet (Rocketry enables bodies in later
work, #3822). On staging the count comes from `PrecursorCount(body)`, which reads the `precursorCounts` map (same
file) and nothing populates it. Sites come from `PrecursorRuinSites`: pure per body from the terrain seed and the
start, each on dry ground fitting its footprint, at least `kPrecursorApart` apart and at least `kSpawnKeepOut` from
the start. `SiteOf` dispatches the reserved tile range `kPrecursorTile + k` (like the rift and ring ranges) to the
k-th site; `BuildAround` considers those tile ids like the ring and rift ids, so lazy build and discovery bookkeeping
come free.

**Sets.** A site picks a set whose kind is "ruin" (`PickSet`); the pool set resources/structures/planned_ruin.st
(#3159: kind ruin, biomes any) matches in every biome.

**Keep-outs.** From the start: `kSpawnKeepOut` (code). Ruling: from town centres, the larger of the town radius and
`kSpawnKeepOut` (decisions.md "Explore sites"; not yet code).

**Sentinels.** First: static `guard` lines on the .st sets (the guard mechanism: terrain.sites-placement).
`ruin_sentinel` (resources/data/creatures.txt) has no spawner yet. Live-defence spawns (building or mining near an
active ruin draws sentries) are a later gameplay slice (#3822 ruling). U1 - the shallow-ruin sentinel of the quest
explore_t1_sentinel - resolves with #3563's shallow-ruin build.

Tests: the unit tests Structures.PrecursorRuinSitesComeFromTheSeed, Structures.PrecursorTilesDispatch and
Structures.PrecursorDefaultOffByteIdentical (the unit-test block in src/space/structures.cpp).
