---
id: ui-ux.gotcha-client-cell-numbers
title: A grid cell number from a client names nothing on the host
kind: gotcha
area: ui-ux
topics: [multiplayer, inventory]
sources: ["src/space/hostserver.cpp:RemoteHeldData", "src/space/ranged.cpp:Ranged_MakeShot", "src/engine/netproto.h", "#3472"]
paths: [src/space/hostserver.cpp, src/space/ranged.cpp, src/engine/netproto.h]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
The host's mirror of a joined player's inventory is laid out by its own free-cell search (`addInstance`); client drags and Sort
are local only. Never send a cell index to pick one of two same-id items (the #3397 hint was wrong for that reason). Send the
copy's record (item + ItemData string, as MsgSetGem, MsgGearBench, MsgFire and MsgAnimalHit do, #3472) and resolve it on the
host with `Inventory::findInstance(item, data)`; an unknown record falls back to the first copy with that id (safe: the id is
still checked against the player's own inventory). `findInstance(id, "")` finds a copy with no record, so a recordless copy
must be looked up too, or a Rare copy in the bag is used instead. Host helpers: `RemoteHeldData` (hostserver.cpp, melee) and
`Ranged_MakeShot(held, inv, data, ...)` (ranged.cpp).
