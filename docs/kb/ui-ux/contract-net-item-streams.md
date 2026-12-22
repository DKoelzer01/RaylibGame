---
id: ui-ux.contract-net-item-streams
title: "Item-carrying net streams: SendToJoined, MsgGraves and the grave-version resync"
kind: contract
area: ui-ux
topics: [multiplayer, netproto, graves]
sources: ["src/space/hostserver.cpp:SendToJoined", "src/engine/netproto.h:MsgGraves", "src/space/combat.cpp:Combat_GraveVersion", "#486"]
paths: [src/space/hostserver.cpp, src/engine/netproto.h, src/space/combat.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 2689f298 kb-cards-ui-core-inv
status: draft
---
`SendToJoined` (hostserver.cpp) is a template over any message with a NetWrite overload: it serialises once and sends to the peers with `joined` set; it is for data everyone may see. Inventory data goes to its owner or to players near it (a team's graves go to teammates anywhere): `SendInventoryDeltas` takes one connection, chest contents go to players within `kChestRange` (`ChestsNear`), and graves, which carry items, are filtered per recipient (`GraveVisibleTo`, `SendGravesFor`). Use a per-recipient send for new item data. `MsgGraves` (netproto.h) carries grave entries (id, body, local DVec3, owner, name, style, diedAt, dropped, items), capped at 256 (#804). combat.cpp's graveVersion starts at 1 and bumps on every grave change; `Combat_GraveVersion()` exposes it, and when `Combat_GraveVersion() != gravesSent` the host sends each joined player their filtered list (hostserver.cpp). Reach: kGraveReach = 2.5 (combat.cpp); kMachineRange = 150.0f, kChestRange = 10.0f (hostserver.cpp).

Why: the host resends a player's whole filtered list, not deltas, when it changes (on a version bump, and also checked at 2 Hz), and the 256 cap bounds one message. Do not add a 257th grave without raising the cap or chunking.
