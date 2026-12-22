---
id: ui-ux.subsystem-dungeon-trap-remotes
title: "Dungeon traps for joined players: the host checks a remote feed and sends TrapFx"
kind: subsystem
area: ui-ux
topics: [multiplayer, dungeons, traps]
sources: ["src/space/dungeontraps.cpp:DungeonTraps_Update", "src/space/dungeontraps.cpp:DungeonTraps_NetFx", "src/space/hostserver.cpp:DungeonTraps_FeedRemotes", "src/space/netclient.cpp:OnMessage", tests/scenarios/net_trap_plate.cpp, "#3945"]
paths: [src/space/dungeontraps.cpp, src/space/hostserver.cpp, src/space/netclient.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 c397ab50 coordinator-22
status: draft
---
`FeetNear` in `dungeontraps.cpp` looks at the local player only. That is by design: do not read it alone when auditing how a
joined player meets a trap (that reading is what #3945 reported).

**Host.** Each step `hostserver.cpp` builds a `DungeonTrapRemote` feed of the joined sessions (body, feet, survival, player)
and passes it to `DungeonTraps_FeedRemotes`. `DungeonTraps_Update` scans for traps round those feet too, triggers on them,
and applies block damage to them with `Combat_DamageFor`. The host then takes the queued effects (`DungeonTraps_TakeFx`)
and sends each as `NetMsg::TrapFx`, unreliably, to the joined peers on the same body.

**Client.** `netclient.cpp:OnMessage` counts `trapFxMsgs` and calls `DungeonTraps_NetFx`, which plays the trigger sound
(`TrapFxSound`: plate click or dart hiss) and adds the falling block or dart to animate. The client never edits the plot;
the host's part edits spend the plate. `NetFx` has that one game caller, behind `gNetRole == NetRole::Client` (a unit test is the
other), so an effect added there does not play a second time on the host or in single player.

**Tests.** Scenario `net/trap-plate`; unit tests `DungeonTraps.NetFxIgnoresUnknownBody` and `DungeonTraps.TrapFxSoundMapsKinds`.
