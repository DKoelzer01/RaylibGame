---
id: ui-ux.contract-host-fx-broadcast
title: "Host one-shot effects: how they reach joined players, and how far"
kind: contract
area: ui-ux
topics: [multiplayer, netcode, effects]
sources: ["src/space/hostserver.cpp:Host_SpellFx", "src/space/hostserver.cpp:Host_CaveGasBlast", "src/space/hostserver.cpp:SendCreatureFx", "src/space/dungeontraps.cpp:DungeonTraps_TakeFx"]
paths: [src/space/hostserver.cpp, src/space/dungeontraps.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 714cae09 coordinator-19
status: draft
---
A host event that clients only show reaches them in one of these ways; copy the closest.

- **Direct send at the event:** `Host_CaveGasBlast` builds one message and sends it to each joined player on the same body within its `kRange`.
- **With a caster:** `Host_SpellFx` does the same, and also sends to a joined caster's own session wherever it is.
- **Module queue drained by the host:** dungeon traps push `MsgTrapFx` under `Net_IsAuthority()`; `Host_Update` takes the queue with `DungeonTraps_TakeFx` and sends to every joined player on the same body, with no range check. `SendCreatureFx` drains the creature queue the same way but filters by range (`NetFxRangeM` for shots, `kNetFxRangeM` for events). Both send unreliably.

All of these skip players who are not joined and (except a `Host_SpellFx` caster) those on another body. The client's handler is in src/space/netclient.cpp:OnMessage (`ui-ux.gotcha-inprocess-clients`).
