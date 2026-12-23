---
id: ui-ux.net-client
title: The client - NetClient states, reconciliation constants, the cast gate
kind: subsystem
area: ui-ux
topics: [multiplayer, client, netcode, prediction]
sources: [src/space/netclient.h, src/space/netclient.cpp:OnMessage, "#327", "#2597", "#3701"]
paths: [src/space/netclient.h, src/space/netclient.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 879ace52 kb-new-cards-ui-build
status: draft
---
`src/space/netclient.*` holds a joined client's connection and mirrors. `struct NetClient` has `enum State { Idle, Connecting, AwaitingWelcome, Joined, Rejected, Closed }`. Calls: `NetClient_Connect`, `NetClient_Update` (once a frame; also pump it during long loads, #1033), `NetClient_Step`, `NetClient_Disconnect`.

**Lifecycle:** connect by IP, `Hello` -> `Welcome` or `Reject`, a ping every second, closed after 10 s of silence (`kClientSilentTimeout = 10.0`; the connect has `kClientConnectTimeout = 10.0`).

**Movement:** the owner predicts its own player and reconciles against `PlayerState` when the error exceeds `kReconcileError = 0.05` m. Other players are drawn `kInterpDelay = 0.1` s in the past and extrapolated at most `kExtrapolate = 0.25` s. The owner's reconcile converts the predicted step (`NetPredicted.body` + `local`) into the host's body frame (`netclient.cpp:InBodyFrame`, with the bodies' current transforms) before comparing it with `c.own.local`; replay applies `aboard` steps as poses instead of walking them.

**Prediction-off fallback (#3701):** `kFallbackCorrections = 8` corrections within `kFallbackWindow = 2` s (GUESS) switch prediction off for `kFallbackHold = 5` s (GUESS): inputs are still sent and the player follows the host's states, smoothed with `kFollowTau = 0.1` s (GUESS; `NetClient_Follow`). A player in fly mode is never switched over. Counter `NetClient.fallbacks`; scenario `net/reparent`.

**Riders (#3701):** aboard a craft (ship pilot seat, rocket cockpit) main.cpp calls `NetClient_AboardStep` (netclient.cpp) instead of predicting: each step carries the seat pose in the fly-pose fields, flagged `MsgInput::aboard`, and the host applies it (`hostserver.cpp:RiderPoseTo`). The first on-foot step after a ride carries the exit pose the same way. A new craft or seat that moves `player.position` must call `NetClient_AboardStep` in its step, or the host's copy stays at the boarding point and the exit snaps back. Tests: `NetProto.AboardStepRoundTrips`, scenario `net/rider-pose`.

**Requests** go through `NetClient_*` functions: `NetClient_SendChat`, `NetClient_RequestEdit`, `NetClient_RequestPart`, `NetClient_Craft`, `NetClient_UseItem`, `NetClient_MachineAction`, `NetClient_SendMapPin`, `NetClient_SendResearchQueue`, `NetClient_SendFocusEdit`, `NetClient_SendTomeUnlock`, `NetClient_Cast`, `NetClient_Fire`, and so on. The server checks each and answers with state (inventory deltas, part edits), never the client's own guess.

**Join sync:** `SyncIndex` / `SyncWant` / `SyncData` / `SyncDone`, a local cache (`NetClient_LoadCache`, `NetClient_SaveCache`), `NetSync_TerrainFingerprint`, and the bake fetch `NetClient_FetchBake`.

**Cast gate (#2597):** the client predicts nothing for spells. `CastGate_MaySend/Sent/Result/MagicState/Winding` hold back a new `CastRequest` while a wind-up bar is shown; `kCastGateTimeout = 3.0` s and `kCastPredictedWindupMs = 350` (the bar's length until `WindupStarted` corrects it; equal to a wand's one-cast wind-up, `ui-ux.spell-cast-flow`) are GUESS values. Unit tests `CastGate.*` (8).

**Several clients in one process** exist only in tests (a real game has one; the menu host's own player is a client of a child-process server). When a host listens in the same process, the host's poll receives every message and hands each client its own (`Host_TakeLocalClientMessages`); otherwise the client polls itself. Such test clients run the whole of `netclient.cpp:OnMessage` and fill their mirrors, but most world-applying parts are skipped (`ui-ux.gotcha-inprocess-clients`).

A client never creates items, pays rewards or edits the world by itself (`ui-ux.gotcha-client-side-rewards`).
