---
id: ui-ux.net-host-server
title: The host server - join lifecycle, per-session players, timeouts
kind: subsystem
area: ui-ux
topics: [multiplayer, server, netcode]
sources: [src/space/hostserver.h, src/space/hostserver.cpp:Host_SilenceLimit, src/space/hostprocess.h, "docs/notes/architecture.md", "#311", "#321", "#327", "#1033", "#2691"]
paths: [src/space/hostserver.h, src/space/hostserver.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 2b63374d kb-uiux-open-cards-3893c
status: draft
---
`src/space/hostserver.*` is the authoritative server. It always runs as a dedicated game.exe process: `--host <save> [--port N] [--seed N] [--autosave-minutes N]` (usually `--headless`) or `--server [cfg]`. The menu's "Host a world" starts such a process as a child and joins it over loopback; it does not host inside the player's process (`ui-ux.net-server-admin-console`). A host and clients share one process only in tests.

**API:** `Host_Start(port, status)`, `Host_Update(world)` once a frame, `Host_Stop`. Settings: `Host_SetPassword`, `Host_SetMaxPlayers`, `Host_SetPvp`, `Host_SetDeathDrops`, `Host_SetMotd`, `Host_SetAutosaveMinutes`. Admin: `Host_Kick`, `Host_Say`, `Host_ListPlayers`, hooks `Host_SetJoinCheck`, `Host_SetChatHandler`, `Host_SetEventHook`. Broadcast helpers for other areas: `Host_BroadcastTerrainEdit`, `Host_BroadcastPartEdits`, `Host_BroadcastForm`, `Host_SpellFx`.

**Defaults:** `kDefaultHostPort = 27015`, `kDefaultAutosaveMinutes = 30.0` (0 = off; it also saves on shutdown).

**Lifecycle (#321):** `Hello` -> `Welcome` (plus the join sync) or `Reject` (`NetReject { Protocol = 1, Build, Password, Full, Banned, NameTaken, Malformed }`). The client pings every second. Nothing heard for 15 s ends the session; a joined client that is still loading gets 120 s (`Host_SilenceLimit(joined, inGame)`, #1033; unit test `HostTimeout.ALoadingClientGetsLongerThanOneInTheGame`). A session belongs to the player's id (`Hello`'s uuid, #346), not the name: the same id coming back gets its old session, also under a new name; a name another id has played under is refused (`NameTaken`, as is an id that is already online); a missing id or a bad name (1-24 characters) is `Malformed`. The header comment "under the same name gets the same session" is older than #346. Admission caps: unit test `HostAdmission.PerAddressAndPendingCaps`.

**Join sync send (#776):** `StepSyncs` compresses each entry when its turn comes and sends it as reliable `SyncData` pieces of `kSyncPiece` bytes, then `SyncDone`. A job waits while `Net_PendingBytes` is over `kSyncMaxPending`, within the `SyncRate()` byte budget. `SyncIndex`, `SyncData`, `SyncDone` and `BakeData` use their own GNS lane (`Net_LaneForMsg`), so their order relative to lane-0 messages such as `Welcome` is not guaranteed. The client places `SyncData` by offset, requires `BakeData` in order, and applies the live edits it queued at `SyncDone` (src/space/netclient.cpp:OnMessage).

**Players (#327):** the server keeps a `Player` per session, steps it from the client's `Input` messages and sends each client an unreliable `PlayerSnapshot` (the players interest management picks) every second sim step: 30 Hz (`kSnapshotEvery = 2` in `hostserver.cpp`). Players are named by session number on the wire (`MsgPlayerState::session`), not by a NetId. The owner reconciles, others interpolate (`ui-ux.net-client`).

**Joined-player reads:** host code reads a joined player through, among others, `Host_SpellCaster`, `Host_PlayerLocal` and `Host_ListPlayers` (src/space/hostserver.cpp); the list entries are `HostPlayer { session, name, online, address, uuid }` (hostserver.h, uuid #1868), and a NetId becomes a loaded body only through `Planetoid::findNet` (src/engine/worldtypes.h). The `HostSpellCaster` pointers are into the server's copy of the player and stay valid until the session list changes (`HostSpellCaster` in hostserver.h, #2596). No wire message is needed for a host-side parity check: `Host_SpellCaster` fills `held` (`Host_HeldItem`: what the server lets that session use, "" bare hands), `heldData`, `body` (NetId, 0 = none), `feet` (body-local `Vector3`), `scale`, `forwardLocal`, and returns false when the session is not among the remotes; `Host_ListPlayers` lists every session that has joined this run, offline ones included, in fixed join order (appended at Hello) - remote sessions only. Precedent: `HostFluidFoci` (#3924) iterates the list, skips offline and body-less sessions, turns each `body` NetId with `Planetoid::findNet`; iterate `Host_ListPlayers()` in order for determinism. **Vitals:** `MsgVitals` (src/engine/netproto.h) goes out every `kVitalsEvery = 12` sim steps (5 Hz; hostserver.cpp), separate from the 30 Hz unreliable `PlayerSnapshot`; the client keeps `NetClient::vitals` / `vitalsMsgs` (src/space/netclient.h, #337).

**Incoming messages** pass `NetGuard_Admit` first (`ui-ux.net-guard`); a refused one logs `host: dropped a <name> from session N (B bytes): <why>`, for the first 20 drops only.

**Idle (#2691):** `ServerIdle`: an empty dedicated server pauses after 60 s (GUESS); the clock and the factory jump by the paused time at the first connection (unit test `HostIdle.PausesWhenEmptyAndReportsThePauseOnTheFirstConnection`). `ServerPerf` (#2734) warns once sim-time drops have gone on for 5 s.

**Threads:** the host loop is main-thread. One exception: `StartSync` encodes a join snapshot's terrain regions in a `std::async` worker from immutable `TerrainDeltas` snapshots.

**Tuning env (default on):** `RAYLIBGAME_NET_INTEREST=0` turns interest management off, `RAYLIBGAME_NET_DELTA=0` turns delta snapshots off.

**Test helpers:** `Host_TestGive`, `Host_TestGiveInstance`, `Host_TestMagic`, `Host_TestTeamUp`, `Host_TestPutPlayerAt`, `Host_Give`, `Host_ItemCount`, `Host_InventoryAmount`; counters `Host_CastRequests`, `Host_CastsRefused`, `Host_CastResultsSent`, `Host_SpellFxSent`, `Host_GuardDropped`, `Host_GuardKicks`; `Host_SetLocalClient` / `Host_TakeLocalClientMessages` for in-process clients. Use them in scenarios instead of adding new command-line flags.

Without `ENABLE_GNS` the hosted world still runs but cannot listen.
