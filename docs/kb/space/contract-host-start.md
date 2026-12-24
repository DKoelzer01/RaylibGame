---
id: space.contract-host-start
title: Host_Start registers the host hooks and is the only place the process becomes the host
kind: contract
area: space
topics: [host, hooks, net, claims]
sources: [src/space/hostserver.cpp:Host_Start, src/space/hostserver.h, src/space/main.cpp, "#343", "#1728", "#2789"]
paths: [src/space/hostserver.cpp, src/space/hostserver.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 kbpilot-s2
status: draft
---
`Host_Start(uint16_t port, std::string& status)` (src/space/hostserver.cpp, declared in src/space/hostserver.h) is
the only place (outside tests) gNetRole becomes NetRole::Host, and its only call site is in src/space/main.cpp, reached
by both --host and --server.

Before networking it (main hooks):
- sets the chat filter from the RAYLIBGAME_CHAT_FILTER env flag (default on, #3105);
- registers `ConjuredField_SetSink(Host_BroadcastTerrainEdit)` (#2789);
- sets the contraption hooks `gContraptionEvent`, `gContraptionPlayers`, `gContraptionMayEnter` (#3839) and the `gTreePlants` change hooks (#4325);
- sets `gFactoryCircleTaken` (#5327, the transmutation circle's strain on the taker);
- sets `gFactoryDeliver` (#332, #1102, #1446): what a remote takes from a machine lands in that remote's inventory and reaches its
  client by deltas;
- wraps `gFactoryMade` (#1728), capturing the current hook in a function-local static so a second Host_Start in the
  process does not double-wrap it, and credits `TeamQuests_Made` to the team whose claim covers the plot;
- sets `gSameTeam` (#343, team by name via TeamOfName);
- sets `gRemoteShotHit` (#1222, #3433), forwarding to Host_RemoteShotHit;
- sets `gInOwnerTeamClaim` (#343, whether the named owner's team holds the claim at a position);
- `Fluid::SetFocusSource(HostFluidFoci)` (#3924: the fluid far-skip focus follows every player).

Then Net_Available, Net_Init and Net_Host; on success `listening` is true and status names the port. Each failure
returns false with its own status string ("built without ENABLE_GNS: the world runs, nobody can connect", "network
init failed: ...", "could not listen on port N"). For gSameTeam's contract see `space.contract-combat-sameteam`.
