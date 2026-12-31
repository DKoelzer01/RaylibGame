---
id: ui-ux.gotcha-joined-spawn-beside-host
title: "A joined player spawns beside the start; a distant-player scenario must move them on the host"
kind: gotcha
area: ui-ux
topics: [multiplayer, scenarios, spawn]
sources: ["src/space/hostserver.cpp:SpawnRemote", "src/space/hostserver.cpp:SetInterestCentres", "src/space/hostserver.h:Host_TeleportPlayer", "#3480"]
paths: [src/space/hostserver.cpp, src/space/hostserver.h, src/engine/world.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 c397ab50 coordinator-22
status: draft
---
SpawnRemote (hostserver.cpp) puts a joining client's player beside the world's start spot, offset 3 m per session number. A net scenario that needs a player far from the host's own must move them: `Host_TeleportPlayer(world, session, bodyId, local, hover)`, or `Host_TestPutPlayerAt(world, who, at)` to put one remote player on another's spot; `Host_PlayerLocal` reads where a player is.
Host systems see remote positions through `gInterestCentres` (src/engine/world.h: body, body-local position, session), rebuilt each host tick by SetInterestCentres from online sessions. After a teleport, wait for the entry to be near the new spot before asserting on anything that reads it.
