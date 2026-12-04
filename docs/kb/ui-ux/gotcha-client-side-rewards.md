---
id: ui-ux.gotcha-client-side-rewards
title: A joined client that changes its own inventory creates items the server never had
kind: gotcha
area: ui-ux
topics: [multiplayer, inventory, quests]
sources: ["#816", "#803", src/space/netclient.h]
paths: [src/space/netclient.cpp, src/space/questtree.cpp]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
**Symptom (#816, closed):** a joined player got quest reward berries that vanished from graves and broke later inventory deltas.

**Cause:** the client finished a quest node locally and paid the reward with `inventory.add`. A client's inventory is only a mirror of the server's, updated by `InventoryDelta` messages; anything added locally exists on no server.

**Ruling behind the fix:** rewards go to the completing player and are paid by the server (give on the host, deltas to the client); quests and progression are per team.

**Related (#803, closed):** deltas that arrived before the game attached its inventory to the client were dropped; the mirror must accept deltas from the first one.

**Do:** any code that gives, takes, crafts or pays must run where `Net_IsAuthority()` is true; on a client send a request (`NetClient_*`) and wait for the delta. Items that carry data are invisible to `Inventory::count()`: use `held()`.
