---
id: ui-ux.gotcha-joined-food-never-ages
title: Joined players' food never ages: the only spoil call site is authority-gated and the host never ages Remote inventories
kind: gotcha
area: ui-ux
topics: ["multiplayer", "inventory", "host"]
sources: ["src/space/main.cpp", "src/space/hostserver.cpp:Remote", "src/engine/inventory.cpp:spoil", "src/engine/netproto.h:MsgInventoryDelta", "#3802", "#3906"]
paths: ["src/space/main.cpp", "src/space/hostserver.cpp", "src/engine/inventory.cpp"]
confidence: code-verified
supersedes: []
verified: 2026-12-13 8d1bcd14 UI/UX
status: draft
---

`Inventory::spoil` (food aging, #3802: spent stacks turn to "rot") has one game-code call site: the frame
step in src/space/main.cpp, gated by `Net_IsAuthority() && !loading`. The host never ages joined players'
food either — struct `Remote` (src/space/hostserver.cpp) holds each joined player's Inventory, but no host
path spoils it — and a client never decays its mirror (same authority gate). **In multiplayer, joined
players' food never rots.**

`MsgInventoryDelta` carries a trailing `fresh` field (#3906, src/engine/netproto.h: the ticks the added
stack stays fresh, -1 untracked), so an aged value CAN ride the wire, but nothing on the host produces one
for remotes.

**Fix direction (#3906):** the host ages each `Remote::inventory` with sim ticks and reports the
conversions through the inventory deltas — and a conversion that creates a NEW item id (rot) must re-scan
the grid and add that id to the `before` map first
(ui-ux.gotcha-inventory-deltas-before-map).
