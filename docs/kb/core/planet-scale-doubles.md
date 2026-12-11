---
id: core.planet-scale-doubles
title: Authoritative positions are doubles (DVec3); floats are render-relative only
kind: invariant
area: core
topics: [doubles, precision, floating-origin]
sources: [src/engine/dvec3.h:DVec3, src/engine/scene.h:Scene::renderOrigin, src/engine/worldtypes.h:Planetoid::toLocalD, src/engine/player.h:Player::position, src/engine/worldtypes.h:Planetoid::spinAngle]
paths: [src/engine/dvec3.h, src/engine/scene.h, src/engine/worldtypes.h, src/engine/player.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
World positions that must stay exact are `DVec3` (three doubles, src/engine/dvec3.h): `Player::position`, a body's
`worldPos`, orbit state, `Planetoid::spinAngle[3]`. A float `Vector3` world position is only valid in render space:
`render = world - Scene::renderOrigin`, with the camera kept near the render origin.

Why: floats lose sub-metre precision 10^4-10^5 units from the origin (dvec3.h); at 60 km from a body's centre a float
steps 4-8 mm (worldtypes.h, at `toWorldD`).

Rules for a spec:
- Convert with `DVec3(Vector3)` (explicit) and `.toFloat()`; subtract in double first, then convert the small difference.
- Body-local `Vector3` is fine for things near the surface of one body (animals, voxels); see `core.position-spaces`.
- Never accumulate an angle or a position in float over a long session.

If broken: jitter or steps of millimetres to centimetres far from the origin, growing with distance and play time.
