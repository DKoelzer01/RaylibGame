---
id: terrain.contract-water
title: "Terrain and Water: who promises what"
kind: contract
area: terrain
areas: [terrain, water]
topics: [contract, water, rivers, edits]
sources: [src/engine/voxel.h:PlanetField, src/engine/voxel.h:ChunkWaterGen, src/engine/world.cpp:AfterTerrainEdits, src/engine/rivers.h:RiverNetwork, "#1438", "#359"]
paths: [src/engine/voxel.h, src/engine/voxel.cpp, src/engine/world.cpp, src/engine/rivers.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Terrain
status: reviewed
---
Water's side of this boundary is `water.contract-terrain`; read both.

**Terrain promises**
- Where generated water is and at what level: `PlanetField::waterSourceAt` (`WaterSource` kind 0 none, 1 river,
  2 lake, 3 pond, with the level), `waterElevation` (`kNoWater` where dry), `waterElevationMesh`, `inlandWaterNear`,
  `drainableLake`, `pondCensus`, and the `RiverNetwork` queries (`nearest`, `lakeAt`, `waterfalls`).
- Ground that fits those levels: channels and bowls are cut, never built up (the invariant in
  `terrain.elevation`; the one exception is the freeboard rule); the bed keeps detail noise, rock features and stones (#6097) out of channels
  (`riverChannel`, the `river` weight in `Column3D`), so a reported river is not a dry sandy channel (#1438).
- Chunk meshes carry the generated water surfaces (`BuildChunkWater`, `ChunkWaterGen`, `ChunkWaterCache` with a
  128 MiB cap); how they are drawn is `water.water-mesh` and `water.mesh-chunk-water`.
- After edits, `AfterTerrainEdits` (run by `ApplyTerrainEdits`) calls `Fluid::OnTerrainEdit(p, centre, radius, adds)`
  with `adds = !carve && strength > 0` for a sample of the batch: every `max(1, count/64)`-th edit. Batches under
  128 edits get a call per edit; larger ones at most about 127 calls. (`water.contract-terrain` says "every terrain
  edit": wrong for big batches.) Fluid only queues a command per call.
- The same world on host and client, including the river network's content hash.

**Water promises**
- It owns the fluid simulation, the river release and flow state (`RiverNetwork::flowOf`, `setReachFlow`,
  `stepFlow`; `water.river-release`), and what happens when the player digs beside water
  (`water.gotcha-dig-beside-river`).
- It does not move the ground or the stored levels.

**Shared tests**: the `world/*` river and surface scenarios (`terrain.test-map-world-surface`) and Water's
`water/river-on-ground`.

A change to levels, channel shape or `waterSourceAt` needs both areas' scenarios, and a note to the Water session.
Pending change at this boundary: still water as one rule (#2526, open).
