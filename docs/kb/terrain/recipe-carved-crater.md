---
id: terrain.recipe-carved-crater
title: "A dug crater: a blast-shaped hole via one carved TerrainEdit"
kind: recipe
area: terrain
topics: [terrain-edits, meteor-impact]
sources: ["src/space/events.cpp:Impact", "src/engine/terrainjournal.h:EditCause", "src/engine/voxel.h:TerrainEdit"]
paths: [src/space/events.cpp, src/engine/terrainjournal.h, src/engine/voxel.h, src/engine/terraindeltas.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-16 f906ac75 lw23
status: draft
---
To carve a blast-shaped hole, build one `TerrainEdit` with `carve = true`, `center` and `radius`
(src/engine/voxel.h:TerrainEdit) — carve subtracts exactly that sphere (CSG subtraction). Apply it with
`ApplyTerrainEdit` / `ApplyTerrainEdits` (src/engine/world.cpp) under an `EditCause`; a meteor impact uses
`EditCause::Crater` (src/engine/terrainjournal.h:EditCause). The enum is append-only: `kLastEditCause` must
move to the new last value, and a unit test in src/engine/terrainjournal.cpp requires every value up to it
to have a name — reuse an existing cause; never append a value for a one-off effect.

Worked example — the meteor impact (src/space/events.cpp:Impact): the crater is one edit, centre 1.2 m under
the ground point, radius 3.5 m (~4.7 m deep, ~7 m across per the comment). Async (#2732):
`FoldTerrainEditsAsync(body, {c}, EditCause::Crater)` folds it on a worker (the sync fold cost 130-170 ms on
the main thread); the `Landing` queue (src/space/events.cpp:Landing) drives the stages — once the crater fold
publishes, `PlaceMeteorite` sets the rock half-buried at the bottom and folds its foundation
(`Stage::Foundation`). The sync path (tests): `ApplyTerrainEdit(body, c, EditCause::Crater)`, then place
immediately. The impact also clears trees: `body.trees->addClearing(ground, 6.0f)` guarded by
`if (body.trees)` — a TreeSystem exists only for non-sandbox worlds (src/engine/world.cpp) — plus dust and
debris `ParticleBurst`s.

Depth limit: `TerrainDeltasBuilder::apply` skips every sample the field refuses
(src/engine/terraindeltas.cpp); `PlanetField::editable` is false at or below `mantleRadius` (98.5% of the
radius; src/engine/voxel.cpp:PlanetField::editable), so a deep edit simply carves less. The invariant lives
in card terrain.terrain-edits.
