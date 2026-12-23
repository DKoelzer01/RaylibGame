---
id: progression.contract-multiplayer
title: "The factory in multiplayer: who owns what, what goes on the wire"
kind: contract
area: progression
areas: [progression, ui-ux]
topics: [multiplayer, protocol, factory]
sources: [src/engine/netproto.h:kNetProtocol, src/engine/netproto.h:NetPart, tools/ci/protocol_reservations.txt, src/space/machineact.h, src/engine/factory.h:SetRemote, src/engine/beltsync.h, src/space/research.h, "docs/notes/incidents.md", "#1480"]
paths: [src/engine/netproto.h, tools/ci/protocol_reservations.txt, src/space/machineact.cpp, src/engine/beltsync.cpp, src/space/netguard.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 37dbf6d2b coordinator-15-kbp1
status: reviewed
---
**Ownership.** The host (or dedicated server) runs the only factory sim and owns machines and inventories. A joined
client calls `Factory::SetRemote`: no ticks; it shows what the host sends (`SetRemoteView`, `SetRemoteWorking`,
`gFactoryRemoteWatch`).

**Progression promises:**
- A player's item and setting actions on a machine go through `src/space/machineact.h` (the `MachineAct_*` calls, or
  `gMachineRequest` directly for some, e.g. insert-all). Joined, they become `MachineAction` requests; the server changes
  the machine and answers with inventory deltas. UI code never calls `Factory::Insert` directly for a player. Anvil
  forging is a separate request when joined (`gForgeRequest`, `ForgeAction`); the hand crank (`Factory::Crank`) and the hand pump
  (`Waterworks_HandPump`) are called directly (buildtool.cpp), and when not joined, crafting from nearby chests takes
  items with `Factory::Take` (`Storage_Pull`, storage.cpp).
- A watched machine's screen data is in `MachineView` (for example `runLine`, `alt`, `depositLeft`); which parts of a
  plot work or are stalled or unpowered is in `MachineStates`. Adding a field to a message that is sent is a protocol
  change.
- Belts: the client replays them from `BeltSyncSnapshot` / `BeltSyncStep` with checksums
  (`progression.item-nets-and-belts`).
- Research, blueprints and milestones are team state, sent to late joiners; the queue changes by `MsgResearchQueue`.
- Host only (seen): `Alchemy_Update`, `ResearchGate_Update`, siphon steering in `MagicMachines_Update`. A joined
  player's cache rewards are rolled by the host (`OnCacheAction` -> `Cache_Open`).

**Protocol rules** (UI/UX and Adventure owns netcode):
- `kNetProtocol` is generated from the file names in `src/engine/protocol/` (#5619; `core.versioned-numbers`): a wire
  change adds `<issue>-<slug>.txt` there. `tools/ci/net_protocol.sh` prints the current value.
- A new part type changes `NetPart` ids: a protocol file each time.
- A new client-to-server message needs `NetRead`'s validator (netproto.cpp) and `LimitOf` in `src/space/netguard.cpp` or
  the host drops it, and a `NetMsgName` entry so the drop log names it (incidents.md, 2026-11-28).

CLAUDE.md no longer quotes protocol numbers: it points at `docs/notes/sessions.md` (which restates the rule);
`src/engine/protocol/` is the authority.
