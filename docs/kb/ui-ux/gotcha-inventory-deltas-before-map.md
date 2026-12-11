---
id: ui-ux.gotcha-inventory-deltas-before-map
title: SendInventoryDeltas only reports item ids already in the before map
kind: gotcha
area: ui-ux
topics: [multiplayer, inventory, host]
sources: ["src/space/hostserver.cpp:SendInventoryDeltas", "src/space/hostserver.cpp:OnPartRequest"]
paths: [src/space/hostserver.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 e832bc73 kb-review
status: draft
---
Host handlers that change a player's inventory capture a `before` map (item id to amount), change the inventory, then call
`SendInventoryDeltas(conn, inv, before)` (src/space/hostserver.cpp). The function loops over `before` only: an item id that
is not in the map is never reported, so a refund or reward of a NEW kind of item reaches the client as nothing, with no
error. Any loop that grants items it did not list up front must `before.emplace(id, rm.inventory.amount(id))` before the add.
Deltas under 0.005 are dropped, and amounts are rounded to 0.01.
