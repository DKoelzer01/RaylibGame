---
id: core.netid-not-pointers
title: Name bodies and entities by NetId across the network, saves and frames
kind: invariant
area: core
areas: [core, ui-ux]
topics: [netid, multiplayer, saves]
sources: [src/engine/netid.h, src/engine/worldtypes.h:Planetoid::findNet, src/engine/worldtypes.h:Planetoid::find, "#317"]
paths: [src/engine/netid.h, src/engine/worldtypes.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
Replication messages refer to things by `NetId` (uint64_t; kind in the top 8 bits), "never by pointers, vector indices
or the runtime `Planetoid::id` (a per-run counter)" (netid.h).

- `Body`: its place in the system definition's creation order (= its index in the save): the same on every machine
  that generated the world from the seed.
- `RingRock`: ring name hash (24 bits) << 32 | the rock's index.
- `Animal`, `Vehicle`, `Station`: `NetId_Allocate(kind)`, saved with the world, never reused.
- Plots are (body, plot id), parts (plot, part index): `PlotRef`, `PartRef`.

Lookups: `Planetoid::findNet(netId)` (nullptr if not loaded); `Planetoid::find(id)` takes the runtime id.

Not everything follows it: the fluid sim keys by runtime id (`water.frames-doubles-netid`). The Factory keys
bodies by the runtime `Planetoid::id` too: `Factory::Sync` builds `LayoutMsg{ body->id, pl->id, ... }`
(factory.cpp) and the host server keys `Factory::Insert/Take/ChestContents` with `b->id` (hostserver.cpp), so
a scenario calling them must pass `b->id`, never the body's NetId (net/craft-chests, #3912, passed the NetId
and the Insert was silently refunded).

If broken: a client resolves the wrong body or none; changing the creation order of bodies changes Body NetIds and
breaks saves and joins.
