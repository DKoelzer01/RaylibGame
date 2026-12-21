---
id: core.gotcha-collidecache-spaces
title: The player collide cache mixes spaces: body-local centres, world-metre distances, render-space probes
kind: gotcha
area: core
topics: [player, collision, physics]
sources: [src/engine/player.cpp:Player::collideBody, src/engine/player.cpp:Player::refreshCollideCache, src/engine/world.cpp:TerrainSurfaceDistance, src/engine/world.cpp:Planetoid::toLocal, src/engine/terrainjournal.h:EditRecord]
paths: [src/engine/player.cpp, src/engine/world.cpp, src/engine/terrainjournal.h]
confidence: code-verified
supersedes: []
verified: 2026-12-13 59939ba6 Core
status: draft
---
The player collide cache (CollideCache in src/engine/player.cpp) mixes three spaces; comparing two of its fields without converting is a silent bug on any body whose scale is not 1.

- TerrainSurfaceDistance (src/engine/world.cpp) takes a render-space point, converts with Planetoid::toLocal (which divides by the body scale) and returns world metres: (ISO_LEVEL - d) / |gradient| * p.scale; it returns false when the gradient length is under 1e-5.
- collideBody (src/engine/player.cpp) measures at render-space capsule points but stores cache->centre[si] as the body-local point (Planetoid::toLocal) and cache->dist[si] as the world-metre distance.
- EditRecord.lo/hi (src/engine/terrainjournal.h) are body-local boxes: the union of (centre -/+ radius) over the edits.

So cache centres compare directly against edit-record boxes (both body-local), while distances must be scaled first: refreshCollideCache (src/engine/player.cpp) invalidates a sphere when the distance from its centre to the clamped box, measured in body-local units, is at most (dist + margin) * inv, with inv = 1.0f / p->scale and margin = radius + kClearMargin in world metres. Anything else comparing the cache against terrain-edit records must convert the same way.

Related: core.gotcha-collidecache-one-update (the cache lives one update only), core.position-spaces, core.body-transforms.

Docs-only card; no new test.
