---
id: lighting.contract-multiplayer
title: Contract: creatures, shots and hits over the network
kind: contract
area: lighting
areas: [lighting, ui-ux]
topics: [multiplayer, protocol, creatures, projectiles]
sources: [src/space/animals.h:AnimalNet, src/space/animals.h:Animals_CollectNet, src/space/animals.h:gAnimalHitRequest, src/space/projectiles.h:ProjSpawn, src/space/ranged.h, tools/ci/protocol_reservations.txt, "#1222", "#334"]
paths: [src/space/animals.h, src/space/projectiles.h, src/space/ranged.h, src/engine/netproto.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
UI/UX and Adventure owns the transport and `kNetProtocol`; Lighting owns what creature and combat data means.

**Creatures (server authoritative).**
- The server (or host) simulates animals around each player's interest centre. A client with `gAnimalsReplicated` runs no AI and no spawns: it eases each animal toward the last state received and drops one not heard of for 3 s.
- Snapshot: `AnimalNet {netId, species, body, pos, heading, state, health, age, flags}`; flags 1 hostile, 2 angry, 4 winding up a bite; `pos` is body-local. `Animals_CollectNet` / `Animals_ApplyNet`.
- A client's hit is a request: `gAnimalHitRequest(netId, flags, item, data)` (1 heavy, 2 from behind; item + data: the held copy as its record, #3472: the server swings the copy `findInstance` finds in its own inventory, else the first copy with that id); the server applies `Animals_HitNet` / `Animals_HitNetEvent`. `gAnimalUseRequest` likewise.
- Effects: `Animals_TakeFx` / `Animals_ApplyFx(MsgCreatureFx)`; creature shots by `Animals_FxShot(id, body, pos, vel, kind, owner)` and `Animals_FxEnded`.

**Projectiles.**
- Only the authoritative side tests hits. Clients fly copies (`authoritative = false`) that end by `Projectiles_End(id)`.
- Creature shot kinds travel as 0, 1, 2 (`lighting.inv-proj-kind-order`).
- A client's own shot: `gFireRequest(MsgFire)` (carries the copy fired as `item` + `data`, not a grid cell: client and server grid layouts differ, #3472), shown at once by `ShotPredictor` until the server's copy arrives. Server-made shots for joined players use listener 3.

**Player damage** is resolved on the server through `Combat_DamageFor` (the remote-player form of `Combat_Damage`). A creature's bite on a remote player goes out through `gAnimalDamageRemote(session, e)`.

**Visual state:** machine looks send working and idle only; ward and spell effects are triggered by gameplay messages owned by their features.

**Change rules.**
- Any new field in a message, or a new message, is a protocol change: reserve the next number in `tools/ci/protocol_reservations.txt`, note it in netproto.h's history. It is a manual edit, not a code_worker job.
- Item data records in messages must stay sanitized (`lighting.item-data`).
- Known red join-test lines about the creature are UI/UX's (#1421).

Water's side of the same boundary: `water.contract-multiplayer`.
