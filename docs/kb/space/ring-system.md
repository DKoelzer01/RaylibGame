---
id: space.ring-system
title: "The ring: instanced rocks promoted to voxel bodies"
kind: subsystem
area: space
topics: [ring, asteroids, promotion, instancing, saves]
sources: [src/engine/ring.h:RingSystem, src/engine/ring.cpp, src/engine/world.cpp:Rings, resources/data/bodies.txt]
paths: [src/engine/ring.cpp, src/engine/ring.h, src/engine/world.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 46de9de1 fact-check
status: reviewed
---
A `ring` line with an `orbit` becomes one `RingSystem` (list: `Rings()` in world.cpp). Terra's ring `rock` has 60,000
rocks at 50,000 m altitude.

**Far rocks** are instances: `kVariants = 12` meshes at `kLevels = 2` detail levels, sorted into `kBins = 2048`
angular bins and re-binned every `kRebinSeconds = 5` s. With the camera near the band, rocks come from the bins within
about `kSmallReach = 40,000 m`; large rocks are taken from the whole ring. No rock draws beyond `kRockReach = 50,000 m`;
there is also a band (`drawBand`). Drawing hooks into the scene through
`world.drawFarExtra` / `world.drawPassExtra`. About 1% of rocks are 5 times bigger.

**Promotion.** `RingSystem::update(world, foci)` runs once a frame from the streaming update in world.cpp, before LOD
selection; the foci are the camera and every interest centre (every player). It turns a rock near a focus into a real
`Planetoid`:
- reach = max(250 m, 14 x radius) + radius; at most `kMaxPromoted = 16` x the number of foci in total;
- the body is `BodyKind::Asteroid`, `ringRock` = the rock's index, `ringNo` = the ring's number;
- `netId = NetId_Make(NetKind::RingRock, nameHash << 32 | rock)`: stable without being saved;
- surface gravity = clamp(0.8 + 0.006 x r, 0.8, 4.0) m/s^2 with r = radius x `kMeanSurface` (0.72);
- region saves use `regionBodyId(rock) = 1000000 + ringNo x 100000 + rock`.

**Demotion** happens beyond 1.6 x the reach, never while the rock's plot has parts. Edits and plots are kept in a
`dormant` store and come back at the next promotion. Demoting clears `player.nearest` if it pointed at the rock.

**Lanes.** `clearLane` removes rocks in the path of a body that orbits through the ring (pebble). A cleared rock keeps
its index with radius 0 (`space.invariant-ring-rock-index`).

**Saves.** Per touched rock: `ringrock <ringNo> <rock> strokes <N>`, then its plots (`plots2 0` if none) and
machines. Promoted rocks are skipped by the ordinary body save.

**Queries:** `rockPosition`, `promotedBody`, `nearestRock`.

Do not: hold a `Planetoid*` to a ring rock across frames (demotion frees it; keep the netId and use
`Planetoid::findNet`); change how rock positions are generated (saved rocks are found by index). The bench gate: `space.test-map-ring-bench`.
