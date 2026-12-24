---
id: terrain.precursor-ruins
title: "Precursor ruin placement (#3822): the per-body count, the reserved tile range, the pool set, the sentinels"
kind: subsystem
area: terrain
topics: [worldgen, sites, ruin, exploration, precursor]
sources: [src/space/structures.cpp:PrecursorRuinSites, src/space/structures.cpp:PrecursorCount, resources/structures/precursor, resources/data/creatures.txt, "#3822", "#3159", "#3563", "decisions.md Explore sites"]
paths: [src/space/structures.cpp, resources/data/worlds, resources/structures/precursor, resources/data/creatures.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 ec5a7a3b precursor-guards-3822 (coordinator-8)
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

**Sets.** resources/structures/precursor/*.st (Precursor relay, Precursor hall: kind ruin, biomes any), loaded after the
surface sets so their indices stay, and flagged `Set::precursor`. Only precursor sites pick them (`PickSet`'s
`precursor` argument); the surface pool and the ring sites never do. Precursor sites no longer use the other ruin sets
(planned_ruin included): those carry no guard.

**Keep-outs.** From the start: `kSpawnKeepOut` (code). Ruling: from town centres, the larger of the town radius and
`kSpawnKeepOut` (decisions.md "Explore sites"; not yet code).

**Sentinels.** Static `guard ruin_sentinel N R` lines on the precursor sets (the guard mechanism:
terrain.sites-placement), per the #3822 ruling of 2026-12-11: relay 2, hall 4 (GUESS for the playtest). The guard path
(`Animals_Spawn`) reads neither `cap=2` nor `habitat=dungeon` from the ruin_sentinel row in
resources/data/creatures.txt, so a site gets its full count. The sentinel is a tier 3 construct: weak for a first-wave
planet, left for the balance pass. Live-defence spawns (building or mining near an active ruin draws sentries) are a
later gameplay slice. U1 - the shallow-ruin sentinel of the quest explore_t1_sentinel - resolves with #3563's
shallow-ruin build.

Tests: the unit tests Structures.PrecursorRuinSitesComeFromTheSeed, Structures.PrecursorTilesDispatch and
Structures.PrecursorDefaultOffByteIdentical,
Structures.PrecursorSetsStayOutOfTheSurfacePool and Structures.PrecursorSiteSpawnsItsSentinels (the unit-test block in src/space/structures.cpp).
