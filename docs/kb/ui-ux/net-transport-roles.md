---
id: ui-ux.net-transport-roles
title: Transport and roles - net.h, GameNetworkingSockets, ENABLE_GNS, gNetRole
kind: subsystem
area: ui-ux
topics: [multiplayer, netcode, transport]
sources: [src/engine/net.h, src/engine/net.cpp, CMakeLists.txt, "docs/notes/architecture.md#Multiplayer", "#310", "src/engine/net.cpp:Net_LaneForMsg", "#4758"]
paths: [src/engine/net.h, src/engine/net.cpp, CMakeLists.txt, tools/build_gns.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-12 879ace52 kb-new-cards-ui-build
status: draft
---
`src/engine/net.h` is the only transport API: `Net_Available`, `Net_Init`, `Net_Shutdown`, `Net_Host(port)`, `Net_Connect(address)`, `Net_Poll`, `Net_Send(conn, data, size, reliable)`, `Net_Receive`, `Net_Close`. It wraps GameNetworkingSockets (GNS). The real implementation is compiled only with `-DENABLE_GNS=ON` (after `tools/build_gns.sh`); otherwise the same functions are stubs and `Net_Available()` is false.

**Roles:** `enum NetRole { Offline, Host, Client }` in the global `gNetRole`; `Net_IsAuthority()` is true for Offline and Host. Offline and Host roll gameplay and world events; a Client applies what the host sends. Code that changes world state must check authority, not "am I offline".

**Bad network for tests:** `Net_SetFakeConditions(lagMs, lossPercent)` and `Net_SetConditions(NetConditions{lagMs, jitterMs, lossPct, reorderPct, seed})`; env `RAYLIBGAME_NET_SEED` seeds it (`ui-ux.switch-net-test-env`). Scenarios `net/creative-fly-lag` and `net/late-join-lag` use these.

**Diagnostics:** `Net_SendFailureSummary` (#1836: refused sends counted per type and result; unit test `Net.RefusedSendsAreCountedPerTypeAndResult`), `Net_Traffic`. A net scenario needs no extra engine accessor for send counters: `Net_Traffic()` lists every connection seen (ids for `Net_PendingBytes(conn)` and `Net_QueueStatus(conn, out)`), and `Net_ReliableSendFailures()` / `Net_SendFailures()` are process-wide (all in `net.h`).

**Lanes (#4758):** two send lanes per connection. `Net_SetLanes` (`net.cpp:OnStatus`, on Connected) calls `ConfigureConnectionLanes` with priorities 0 and 10 (larger is sent later). The pure helper `Net_LaneForMsg` puts `SyncIndex`, `SyncData`, `SyncDone` and `BakeData` on lane 1, everything else on lane 0; only order within one lane holds, so `SyncDone` shares the data's lane. A non-zero lane goes through `AllocateMessage` + `SendMessages` (`m_idxLane`), because `SendMessageToConnection` carries no lane. A new bulk message must be added to `Net_LaneForMsg`.

**Messages** above the transport are plain byte buffers built by `src/engine/netproto.*` (`ui-ux.net-protocol`). Reliable is used for state changes; `PlayerState` goes unreliable at 30 Hz (`ui-ux.net-host-server`).

**ENABLE_GNS** (`CMakeLists.txt`: `option(ENABLE_GNS ... OFF)`, `GNS_ROOT` default `deps/gns/install`): off by default, so in the agent build `net.*` are stubs, a host runs its world but cannot listen, and `--test-net` and every `net/*` scenario pass with one SKIP check. A green local net scenario may have tested nothing: look for the SKIP in `results.json`. Real coverage comes from the runner (its build has GNS) and playtest builds. Configure fails with a clear message when the GNS libraries are missing: run `tools/build_gns.sh` first.

GNS is not vendored: deps/gns is gitignored (the CMakeLists.txt:27 comment; `GNS_ROOT` defaults to deps/gns/install at :31) and tools/build_gns.sh:20 pins GNS_VERSION=1.4.1, so the GNS config names net.cpp uses cannot be checked against GNS headers until the build has run. Outside test code, the only GNS config names `net.cpp` uses are `k_ESteamNetworkingConfig_SendBufferSize` and `k_ESteamNetworkingConfig_Callback_ConnectionStatusChanged`. The send rates are left at the GNS defaults (`ui-ux.gotcha-sendrate-limits-are-guesses`, #3702).

**Threads:** our code polls on the main thread (`Net_Poll`, `Net_Receive`); there is no thread or mutex in `net.cpp` (GNS has its own internal ones).

Do not call GNS directly outside `net.cpp`; keep GNS types inside it; guard test code at run time, not with `#ifdef`. A net scenario must pass with one SKIP check when the host cannot listen: the scenarios test `!Host_Listening()` (`ui-ux.test-map-net-scenarios`).
