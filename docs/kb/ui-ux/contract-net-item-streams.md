---
id: ui-ux.contract-net-item-streams
title: Item-carrying net streams: SendToJoined, MsgGraves and the grave-version resync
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
`SendToJoined` (hostserver.cpp) is a template over any message with a NetWrite overload: it serialises once and sends to the peers with `joined` set - the pattern for item-carrying streams. `MsgGraves` (netproto.h) carries grave entries (id, body, local DVec3, owner, name, style, diedAt), capped at 256 (#804). combat.cpp's graveVersion starts at 1 and bumps on every grave change; `Combat_GraveVersion()` exposes it, and the host resends the full list when `Combat_GraveVersion() != gravesSent` (hostserver.cpp). Reach: kGraveReach = 2.5f (combat.cpp); kMachineRange = 150.0f, kChestRange = 10.0f (hostserver.cpp).

Why: clients resync graves on version mismatch instead of deltas, and the 256 cap bounds one message. Do not add a 257th grave without raising the cap or chunking.
