---
id: ui-ux.filemap-multiplayer
title: Which multiplayer file holds what
kind: filemap
area: ui-ux
topics: [multiplayer, netcode, filemap]
sources: [src/engine/net.h, src/engine/netproto.h, src/engine/netid.h, src/space/hostserver.h, src/space/netclient.h, src/space/netguard.h, src/space/netinterest.h, tools/ci/scenario_map.txt]
paths: [src/engine/net.h, src/engine/netproto.h, src/space/hostserver.h, src/space/netclient.h, src/space/netguard.h, src/space/netinterest.h, tools/ci/scenario_map.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
**src/engine**
- `net.h/.cpp`: the transport over GNS, roles (`gNetRole`), fake network conditions.
- `netproto.h/.cpp`: `kNetProtocol`, `enum class NetMsg`, every `MsgX` struct, `NetWrite`/`NetRead`, `NetMsgName`, `NetPeek`, `ParseAny`, `NetProto_Test`, unit tests `NetProto.*`.
- `netid.h`: `NetId`, `NetKind`, `PlotRef`, `PartRef`.
- `simclock.h`: the 60 Hz step clock. `playerinput.h/.cpp`: `Act`, `PlayerInput`, bindings, scripted input.
- `joininfo`, `beltsync`: join information and belt checksums/resync (not read for this card; belts are Progression's feature).
- `saveversion.h`: `kSaveVersion` (reserved in `tools/ci/protocol_reservations.txt`).
- `protocol/*.txt`: one file per wire change; `kNetProtocol` is generated from their names (`cmake/net_protocol.cmake`).

**src/space**
- `hostserver.h/.cpp`: the server (sessions, join, per-session players, broadcasts, `Host_Test*`).
- `netclient.h/.cpp`: the client (states, requests, sync, reconciliation, `CastGate`).
- `netguard.h/.cpp`: rate limits per message kind.
- `netinterest.h/.cpp`: which entities a session is sent and how often (`Interest_Select`, `Interest_Rate`, `Interest_EditRelevant`; `--test-net-interest`, #340; budget `RAYLIBGAME_NET_BUDGET_KBPS`).
- `playersession.h`: per-player state.
- `serveradmin`, `serverconsole`, `hostprocess`, `commandline`: admin roles and bans, the dedicated server's config, console and shutdown, the menu's child-process host, chat and commands (`ui-ux.net-server-admin-console`).
- `mpbots`: `--bots N` test players (`RAYLIBGAME_MP_CSV` trace).
- `claims`, `teamstore` (`ui-ux.net-claims-teamstore`), `teamquests`, `playerrecord` (saved player records; not read).
- `main.cpp`: the flags (`ui-ux.switch-server-command-line`), the join flow and the autosave gate.

**Lists:** `tools/ci/protocol_reservations.txt` (save and bake numbers), `tools/ci/scenario_map.txt` (a change to `net*`, `hostserver`, `hostprocess`, `serveradmin`, `claims`, `mpbots`, `gamesave` or `tools/test_server.sh`/`test_join.sh` selects `SERVER,tag:world` on the runner).

**Tests:** `tests/scenarios/net_*.cpp` (`ui-ux.test-map-net`).
