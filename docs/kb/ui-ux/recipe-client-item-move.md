---
id: ui-ux.recipe-client-item-move
title: Recipe: a joined client's item move returns the stack, sends a request, lets the delta correct
kind: recipe
area: ui-ux
topics: ["multiplayer", "ui", "inventory"]
sources: ["src/space/gameui.cpp", "src/space/netclient.cpp:NetClient_GearBench", "#3345"]
paths: ["src/space/gameui.cpp", "src/space/netclient.cpp"]
confidence: code-verified
supersedes: []
verified: 2026-12-13 8d1bcd14 UI/UX
status: draft
---

When a joined client's UI action moves an item (set a gem, combine, equip, craft), the established shape
is the SetGem combine case in src/space/gameui.cpp:

1. **Return the held/cursor stack to the client's own inventory** (`inventory.addAmount(held...)`, then
   an empty slot) — the code comment says why: the server knows no cursor, so the client's local
   cursor/inventory state is never authoritative.
2. **Send the request** through the request hook / NetClient API (the SetGem case calls
   `gSetGemRequest`; the gear bench uses `NetClient_GearBench` in src/space/netclient.cpp).
3. **Do not apply the move locally** — the server applies the action to the inventory it keeps and the
   resulting InventoryDelta corrects the client's mirror.

The armour equip panel's joined branch (#3345) follows it. This is the concrete UI shape of
ui-ux.gotcha-client-side-rewards for item moves: a client that mutates its own inventory past the request
creates items the server never had.
