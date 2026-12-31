---
id: ui-ux.recipe-onmessage-injection
title: "Recipe: unit-test netclient OnMessage headless — gNetRole defaults to Offline, no role setup"
kind: recipe
area: ui-ux
topics: ["multiplayer", "testing", "netclient"]
sources: ["src/engine/net.h:NetRole", "src/space/netclient.cpp:OnMessage", "ui-ux.gotcha-inprocess-clients"]
paths: ["src/space/netclient.cpp", "src/engine/net.h"]
confidence: code-verified
supersedes: []
verified: 2026-12-13 8d1bcd14 UI/UX
status: draft
---

`OnMessage` (src/space/netclient.cpp) can be unit-tested with no session, no LocalSession and no role setup:

1. Encode: `NetWriter wr; NetWrite(wr, msg); NetMessage m; m.data = wr.bytes;`
2. Set the state most cases guard on: `NetClient c; c.state = NetClient::State::Joined;` (the Joined
   check is in e.g. the Damage and Vitals cases).
3. Inject: `OnMessage(c, m);` and assert the mirror fields.

**Why no role setup:** `gNetRole` is an inline global initialized to `NetRole::Offline` (src/engine/net.h).
Everything in `OnMessage` behind `if (gNetRole != NetRole::Client) return;` is therefore skipped in a unit
test, while mirror-field recording placed BEFORE that early return runs for any injected message — the
same split as ui-ux.gotcha-inprocess-clients, except the cases with no role check (e.g. FlareThrow; TerrainEdit and
PlotEdit check `Host_Listening()` instead).

**Corollary:** a new MsgX mirror field is only testable headless if its recording sits before the
`gNetRole` check; recording after it only runs in a test that sets `gNetRole = NetRole::Client`. The existing netclient unit tests
(the damage-mirror EXPECTs and the rest) live in the `#ifdef RAYLIBGAME_UNIT_TESTS` blocks at the end of
netclient.cpp — new netclient unit tests go there, not in tests/unit.

**To test the apply side:** set `gNetRole = NetRole::Client` for the injection and restore it afterwards. Example: the
`TreePlants` case counts `c.treePlantMsgs` before the role check and changes `gTreePlants` only after it.
