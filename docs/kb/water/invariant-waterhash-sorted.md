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
verified: 2026-12-22 1d40db8b kb-factcheck-water1-3893
status: draft
---
`WaterHash` in `src/space/scenario.cpp` collects each site's brick keys, sorts them, then hashes the values. The container type or iteration order of `WaterField::Site::bricks` (a `shared_ptr<const SiteMap>`, #472) therefore cannot change the hash: a rehash, a different map type or copy-on-write sharing of unchanged site maps between snapshots leaves it the same.

Why it matters: publish shares unchanged site maps by pointer (#472); with this sort, how a map was built or shared does not show in the scenario hash.

**Not:** do not hash in map iteration order in a new scenario helper, and do not remove the sort as redundant.
