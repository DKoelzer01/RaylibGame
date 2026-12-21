---
id: progression.contract-multiplayer
title: The factory in multiplayer: who owns what, what goes on the wire
kind: contract
area: progression
areas: [progression, ui-ux]
topics: [multiplayer, protocol, factory]
sources: [src/engine/netproto.h:kNetProtocol, src/engine/netproto.h:NetPart, tools/ci/protocol_reservations.txt, src/space/machineact.h, src/engine/factory.h:SetRemote, src/engine/beltsync.h, src/space/research.h, "docs/notes/incidents.md", "#1480"]
paths: [src/engine/netproto.h, tools/ci/protocol_reservations.txt, src/space/machineact.cpp, src/engine/beltsync.cpp, src/space/netguard.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 33c3f7b8 Progression
status: reviewed
---
**Ownership.** The host (or dedicated server) runs the only factory sim and owns machines and inventories. A joined
client calls `Factory::SetRemote`: no ticks; it shows what the host sends (`SetRemoteView`, `SetRemoteWorking`,
`gFactoryRemoteWatch`).

**Progression promises:**
- Every player action on a machine goes through `src/space/machineact.h`. Joined, it becomes a `MachineAction` request;
  the server changes the machine and answers with inventory deltas. UI code never calls `Factory::Insert` directly for
  a player.
- Anything the client must show is in `MachineView` (for example `runLine`, `alt`, `depositLeft`). Adding a field to a
  view that is sent is a protocol change.
- Belts: the client replays them from `BeltSyncSnapshot` / `BeltSyncStep` with checksums
  (`progression.item-nets-and-belts`).
- Research, blueprints and milestones are team state, sent to late joiners; the queue changes by `MsgResearchQueue`.
- Host only (seen): `Alchemy_Update`, `ResearchGate_Update`, siphon steering in `MagicMachines_Update`. Cache reward
  rolls: unverified.

**Protocol rules** (UI/UX and Adventure owns netcode):
- The current `kNetProtocol` is the `constexpr` in `src/engine/netproto.h` and the highest reserved number is the last
  `kNetProtocol` line of `tools/ci/protocol_reservations.txt`; read both, never trust a number quoted in a card. Reserve
  the next number in `tools/ci/protocol_reservations.txt` (a static check
  compares it, #1480 (static check: kNetProtocol matches a reservations file)) and add a line to the history comment in
  `src/engine/netproto.h`. Check open PRs first: numbers have clashed twice (incidents.md, 2026-11-27 and 2026-11-28).
- A new part type changes `NetPart` ids: a protocol number each time (81, 83 and 88 were part types).
- A new client-to-server message needs three places or it is dropped: `NetMsgName`, `NetRead`'s validator, and `LimitOf`
  in `src/space/netguard.cpp` (incidents.md, 2026-11-28).

CLAUDE.md no longer quotes protocol numbers: it points at `docs/notes/sessions.md` (which restates the reservation rule);
`tools/ci/protocol_reservations.txt` is the authority.
