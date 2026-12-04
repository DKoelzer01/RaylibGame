---
id: terrain.contract-gameplay-queries
title: Terrain queries other areas call
kind: contract
area: terrain
areas: [terrain, creatures, adventure, progression]
topics: [contract, queries, creatures, structures, ui]
sources: [src/engine/voxel.h:PlanetField, src/engine/world.h, src/engine/world.cpp:RaycastTerrain, "#1468", "#1171"]
paths: [src/engine/voxel.h, src/engine/world.h, src/engine/world.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Terrain
status: reviewed
---
Read-only queries on the field (`const` methods). They may be called from any thread: `DensityField`'s contract
(`src/engine/voxel.h`) is "immutable and thread-safe", and the field's lazy state is guarded (per-thread caches,
`std::call_once`, locked shards; `terrain.gotcha-thread-local-caches`). Not read one by one in review; a new query
must keep the contract. `RiverNetwork` flow writes (`setReachFlow`, `stepFlow`) take their own lock.

**Ground**: `PlanetField::elevation(dir, footprint)` (expensive: cache or batch), `DensityField::density` and
`normal`, `RaycastTerrain`, `TerrainSurfaceDistance` (`src/engine/world.h`), `findSpawnDir`, `cliffFace`.

**Climate and biome**: `climateAt`, `biomeAt` / `biomeOf`, `variantAt`, `swampWeight`.

**Water** (see `terrain.contract-water`): `waterSourceAt`, `waterElevation`, `inlandWaterNear`, `pondCensus`.

**Caves and underground** (creatures spawn from these; structures join the graph, #1468):
`nearestCaveMouth(kind)` (-1 any, 0 hillside, 1 karst sink, 2 resurgence, 3 chamber centre), `caveMouthsList`,
`caveSpansNear`, `caveEntrancesNear` (never returns a chamber centre: unit test `Voxel.ChamberCentreIsNoEntrance`),
`caveLinksNear`, `shaftsNear`, `faultFissuresNear`. Queries round the planet centre return nothing
(`Voxel.CaveQueriesAtTheCentreReturnNothing`).

**Rock and resources**: `rockTypeAt`, `strataColumn`, the ore, deposit and gem queries (96 m grid).

**Changing the ground**: only through `ApplyTerrainEdits` with `TerrainEdit` strokes (`terrain.terrain-edits`).
Nothing outside Terrain writes density or holds a mutable field.

**What callers may rely on**: answers are deterministic for a seed and settings; answers include the bake but not
the player's edits, except `density`, `RaycastTerrain` and `TerrainSurfaceDistance`, which take them into account.
A feature placed with `elevation` can therefore sit in a hole the player dug: check density at the spot if that
matters.

**What Terrain may change without notice**: where a given cave or pond is after a generation change. Callers must not
store positions of generated features across versions; ask again. The `/locate` command's coverage is the scenario
`world/locate`.
