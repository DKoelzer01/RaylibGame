# Multiplayer

State: Shipped (features.md, 2026-12-08). Area: ui-ux (UI/UX and Adventure owns multiplayer and netcode). Flag: -
(build option `ENABLE_GNS` for the transport). Tracking: #303 (multiplayer epic), #333 (fluids on the server), #336
(vehicles, rockets and stations with several players), #2824 (dedicated server join stall), #3010 (unfill edit
refused on clients), #350 (larger server architecture later), spell grammar phase 8 (multiplayer parity, #2578).

Sources (condensed here on 2026-12-08; the originals stay where they are):
- [docs/multiplayer.md](../../multiplayer.md): architecture ADR draft of 2026-11-14 (#309 under #303). features.md marks
  it stale; this file does not edit it.
- [docs/hosting.md](../../hosting.md): player guide to hosting, joining and the dedicated server (#341)
- docs/project/vision.md, pillar 7
- docs/notes/decisions.md, knowledge-card review rulings (multiplayer fluids)
- staging code (770d59b8), checked with code_grep: src/engine/simclock.h, src/engine/netproto.h, src/engine/net.*,
  src/space/hostserver.cpp, src/space/netclient.h, src/space/netinterest.cpp, CMakeLists.txt

## What it is
Ringbound is multiplayer at full parity: an authoritative server simulates and validates while clients send inputs
and requests. A player can host from the menu (a listen-style host that runs the same server code in a background copy
of the game) or run a dedicated server. Servers are medium sized, 8-32 players, with a shared world, bases and
tier/quest progression, per-player inventory and survival, teams, land claims and PvP. Every feature is expected to
reach multiplayer parity (vision.md, pillar 7).

## Design
(source: docs/multiplayer.md "Decided" and proposals; docs/hosting.md; code where it differs)

Decided in the ADR (user answers on #303, 2026-11-13):
- Authority: authoritative server; clients send inputs and requests.
- Topology: listen server first, the same server code built headless as a dedicated server later.
- Scale: 8-32 players, room for more later (#350).
- Sharing: shared world, bases and tier/quest progression; per-player inventory and survival; PvP and land claims.
- World data: the erosion bake runs once per world on the server, is stored in the save, sent to joining clients and
  cached by hash (the world fingerprint, #316).

Replication (ADR proposals, which the code follows in the main):
- Players, animals, vehicles, rockets: snapshot plus delta, interpolated on clients. Player snapshots are delta-coded
  against acknowledged states (#769).
- Terrain edits, plots, parts, blueprints: reliable ordered events that replay on join.
- Inventories, containers, machines: server state plus reliable events; clients see machine views (#332).
- Fluids: only active bricks near players are streamed; static water is never sent (#333, not built). Ruling
  2026-12-04: multiplayer fluids are server-authoritative on the CPU kernel; clients draw the bricks the server streams.
- Trees, plants, farming: events over the seed-generated base (#335). Time and weather: a server clock plus the seed.
- Positions on the wire are body-local doubles relative to a body's network id, never render or world space.
- Prediction: own movement (with reconciliation), the dig and placement preview and the swing timer are predicted;
  dig results, crafting, machine state and other players are not.
- Vehicles are simulated on the server; time warp is off in multiplayer at first.
- Client-only: particles, ambience, grass, foliage, clouds, LOD and streaming, viewmodel, HUD, screenshots.

Hosting (docs/hosting.md): connect by IP address, UDP port 27015 by default. Host game from the menu (a world closes
for everyone when the host leaves; settings in `<world>.sav.server.cfg`, log in `<world>.sav.server.log`). Dedicated
server via `run_server.bat` or `game.exe --server <cfg>`: defaults 8 players, no password, `server\world.sav`, autosave
every 30 minutes; console commands help, status, list, save, say, kick, stop. A first join fetches the world's changes
and caches them in `saves\client_<name>.sav*`. A Linux build and a Pterodactyl egg are separate work.

What the code says (staging 770d59b8) against the docs:

| Topic | docs/multiplayer.md | Code |
|---|---|---|
| Sim tick | proposed fixed 30 Hz server simulation | `kSimHz = 60` (simclock.h): gameplay in fixed 1/60 s steps, the server's tick rate; the player's 120 Hz collision substeps run inside each step. vision.md's "fixed 60 Hz sim steps" matches the code. |
| Snapshots | proposed 20 Hz | every 2 sim steps = 30 Hz (`kSnapshotEvery`, hostserver.cpp); animals every 6 steps = 10 Hz; far groups slower under the interest budget (netinterest.cpp) |
| Other clocks | factory ticks, fluid every 25 ms | factory and fluid at 20 Hz on the sim clock (factory.h, fluid.h) |
| Client view | not specified | interpolation delay 0.1 s (`kInterpDelay`, netclient.h) |
| Transport | Steam networking sockets: relay, lobbies, invites, rich presence, and connect by IP; GameNetworkingSockets only as a fallback | Valve's open-source GameNetworkingSockets, built static with protobuf, behind the CMake option `ENABLE_GNS` (default OFF in CMakeLists.txt; without it `src/engine/net.*` builds as stubs). Connect by IP (`ConnectByIPAddress`) only; no Steamworks relay, lobby or `ConnectP2P` code found. docs/hosting.md ("by IP address") matches the code. |
| Players | 8-32 | default 8; `max_players` 1-64 in the server config (serverconsole.cpp) |
| Protocol | not specified | `kNetProtocol = 104` (src/engine/netproto.h on staging cb6f5952; 102-104 are the #3354 gear stations: reforge, affix transfer, socketing); the handshake refuses a mismatch; since #5619 the value is generated: to change the wire, add a protocol file under src/engine/protocol/ |
| Status | "draft for review", phase 1 steps proposed | features.md: Shipped; host game, dedicated server, crafting, machines, claims, teams, combat and spell casts all have protocol versions |

## Decisions
- 2026-11-13 (user, #303): the "Decided" rows above (authority, listen server first, transport choice, 8-32 players,
  sharing, world data). The transport ruling named Steam networking sockets with relay and lobbies plus connect by IP;
  the code uses GameNetworkingSockets by IP only (see the table). No later ruling that changes the transport was found
  in decisions.md.
- 2026-12-04 (user, knowledge-card review): multiplayer fluids, when built, are server-authoritative on the CPU kernel.
- 2026-12-08 (user, vision confirmed): every feature reaches multiplayer parity; peer-to-peer lockstep is out of scope.

## Build status and steps
Shipped on staging: host game and dedicated server on GameNetworkingSockets by IP, 60 Hz authoritative sim, 30 Hz
delta-coded snapshots, network interest budgets. Open work (gh api, 2026-12-08): #303 epic open; #333 server fluids;
#336 vehicles, rockets and stations with several players; #2824 dedicated server join stall (WorldFingerprint holds the
main thread 28-46 s, clients time out); #3010 clients refuse the host's unfill edit; #350 a larger-server design note;
spell grammar phase 8 (multiplayer parity, #2578). Steam relay, lobbies, invites and rich presence: not built (unknown
whether still planned).

## Open questions
- ~~Whether Steam relay and lobbies are still wanted~~: answered 2026-12-08 (user): still wanted; GameNetworkingSockets
  by IP is what ships today.
- Whether the ADR's proposed 30 Hz sim and 20 Hz snapshots were ever ruled on; the code runs 60 Hz and 30 Hz.
- Time warp in multiplayer (ADR proposal 6: off at first, later by vote): build state unknown.

## Not reached
Nothing: all assigned sources were read. docs/multiplayer.md and docs/hosting.md were not edited.
