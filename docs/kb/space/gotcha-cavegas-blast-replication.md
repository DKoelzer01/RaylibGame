---
id: space.gotcha-cavegas-blast-replication
title: "Methane blast: ignition and blast history are host-only; joined clients get the burn-off and fx from a CaveGasBlast message"
kind: gotcha
area: space
topics: [cave-gas, methane, multiplayer]
sources: [src/space/cavegas.cpp:SetOff, src/space/cavegas.cpp:CaveGas_BlastSeen, src/space/hostserver.cpp:Host_CaveGasBlast, src/space/netclient.cpp, src/space/survival.cpp, "#3907", "#3910"]
paths: [src/space/cavegas.cpp, src/space/cavegas.h, src/space/hostserver.cpp, src/space/netclient.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1b75574b kbs1-g1
status: draft
---
**Who ignites.** Only the authority: `CaveGas_Update` (src/space/cavegas.cpp) sets a methane pocket off in its `Net_IsAuthority()` block - a flame in the pocket (a placed torch or campfire via IgnitePlacedFlames, or the local player's held torch), plus (#3910) the host checks each joined player's held light itself (Host_ListPlayers, Host_SpellCaster, Hotbar_IsLight). A joined client never calls `SetOff`.
The placed-flame and joined players' checks run first, whatever the host's own player is doing (#5567, #5763): placed
flames are checked every 0.25 s round every living player, host and joined (plots within 120 m, pockets within 40 m,
gathered per body). The rest of `CaveGas_Update` (the local held torch, warning, hiss, haze) returns early while the
local player is dead, has no nearest body, or that body has no `PlanetField` (an asteroid) and there are no test pockets.

**What replicates.** `SetOff` marks the pocket burnt (burntUntil, kBurnTime), records the blast in the host-only history, plays `BlastFx` (Fire and Smoke bursts, the thunder_near sound) and calls `Host_CaveGasBlast` (hostserver.cpp): a NetMsg::CaveGasBlast (#3907) to the joined players on that body within its range constant (the Host_SpellFx pattern). netclient.cpp passes it to `CaveGas_BlastSeen`: the same burn-off, the same fx, the blast counted - but no history entry ("the host keeps it").

**Gotcha.** `CaveGas_BlastDamage` reads that history and only the authority has one: a joined client's history stays empty, so blast damage never comes from the client's local state - cavegas.h: "the host (or single player) applies damage, in each player's survival step; clients show the warnings and the haze from the same field."

**Seed-pure pockets.** Pockets are a pure function of the world seed (cavegas.h: nothing saved, nothing sent): `CaveGas_PocketsNear` hashes the terrain seed per cave span, masks each id to 31 bits: every peer agrees on pockets and ids, so an id is safe on the wire (CaveGasBlast carries one).
