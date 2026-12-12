---
id: water.invariant-waterhash-sorted
title: WaterHash sorts brick keys, so site-map iteration order cannot change a scenario hash
kind: invariant
area: water
topics: [fluids, scenarios, determinism, publish]
sources: [src/space/scenario.cpp:WaterHash, src/engine/waterfield.h:WaterField::Site, "#472"]
paths: [src/space/scenario.cpp, src/engine/waterfield.h]
confidence: code-verified
supersedes: []
verified: 2026-12-12 af46558e kb-cards
status: draft
---
`WaterHash` in `src/space/scenario.cpp` collects each site's brick keys, sorts them, then hashes the values. The container type or iteration order of `WaterField::Site::bricks` (now a `shared_ptr<SiteMap>`, #472) therefore cannot change the hash: a rehash, a different map type or copy-on-write sharing of unchanged site maps between snapshots keeps scenario results bit-identical.

Why it matters: #472's publish shares unchanged site maps by pointer; this sort is what lets that change land with no scenario hash drift.

**Not:** do not hash in map iteration order in a new scenario helper, and do not remove the sort as redundant.
