---
id: ui-ux.gotcha-inprocess-clients
title: In-process test clients fill their mirrors but do not apply state to the world
kind: gotcha
area: ui-ux
topics: [scenarios, multiplayer, testing]
sources: [src/space/netclient.cpp:OnMessage, src/space/netclient.h, src/space/hostserver.h:Host_SetLocalClient, tests/scenarios/net_team_store.cpp]
paths: [src/space/netclient.cpp, src/space/netclient.h, src/space/hostserver.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
**Symptom:** a `net/*` or `magic/*-join` scenario passes but the bug remains in a real joined game, or a check on "the client's world" never becomes true.

**Cause:** the scenario's game is the host; its extra `NetClient` objects live in the same process (real sockets). `netclient.cpp:OnMessage` runs for them and fills the client's own fields (roster, chat, vitals, team, magic, cast results, last SpellFx, tome pages, counters; `InventoryDelta` into an attached `c.inventory`). There is one world, the host's, so:
- `TerrainEdit` and `PlotEdit` only count (`if (Host_Listening()) return;`); sync entries are hash-checked, not installed;
- everything behind `gNetRole == NetRole::Client` is skipped: world time, vitals, plants, team quests, team store, focus-book mirror, SpellFx drawing.
- Machine views and `Claims_SetMirror` are applied anyway.
- `FlareThrow` has no role check (`netclient.cpp:OnMessage`): an in-process client within range spawns a second flare in the host's world, so `Flares_Count` rises by the host's flare plus one per such client.

**Do:** assert host state with `Host_Test*` / `Host_ItemCount`, client state from `NetClient` fields. What a client applies or draws needs two processes (`tools/test_join.sh`) or a playtest.
