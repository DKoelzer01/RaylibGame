---
id: ui-ux.contract-network-protocol
title: Contract - every area's replicated feature rides this protocol
kind: contract
area: ui-ux
areas: [ui-ux, progression, lighting, water, space, terrain]
topics: [multiplayer, protocol, contract]
sources: [src/engine/netproto.h, src/space/netguard.cpp:LimitOf, src/space/hostserver.h, src/space/netclient.h, tools/ci/protocol_reservations.txt, "CLAUDE.md kNetProtocol", "CLAUDE.md Part/type order"]
paths: [src/engine/netproto.h, src/engine/netproto.cpp, src/space/netguard.cpp, tools/ci/protocol_reservations.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
**UI/UX promises:** one wire format (`src/engine/netproto.*`), one guard (`netguard`), one server loop (`hostserver`) and one client (`netclient`); a `Hello` that refuses a client whose `kNetProtocol` or build differs; server authority for every state change; broadcast helpers other areas call (`Host_BroadcastTerrainEdit`, `Host_BroadcastPartEdits`, `Host_BroadcastForm`, `Host_SpellFx`) and request functions on the client (`NetClient_RequestEdit`, `NetClient_RequestPart`, `NetClient_MachineAction`, `NetClient_Craft`...).

**Every area that replicates something promises:**
- gameplay state changes only where `Net_IsAuthority()`; a client sends a request and applies what comes back;
- a new or changed message follows `ui-ux.recipe-add-a-netmsg` and reserves its `kNetProtocol` number first (`ui-ux.invariant-protocol-bump-reservation`);
- positions are body-local (`ui-ux.net-protocol`), things are named by NetId, PlotRef or PartRef (`ui-ux.net-protocol`);
- new part types append at the end of the type list (saves and wire part ids depend on the order) and bump the protocol;
- per-world state that a late joiner needs is sent in the join sync, not assumed from the client's files;
- a `net/<name>` scenario with a joined client proves it (`ui-ux.test-map-net`).

**Known gaps by design:** fluids are not replicated at all (`water.contract-multiplayer`); a joined client is not told the spell deck position; in-process test clients do not apply state (`ui-ux.gotcha-inprocess-clients`).

**Who edits what:** the feature's area writes its message and handlers inside these files; UI/UX reviews protocol and guard changes. Protocol and save changes are manual edits, not code_worker jobs (CLAUDE.md).
