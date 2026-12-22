---
id: ui-ux.contract-craft-request-entry
title: "Crafting request entry points: Crafting_Request pulls from nearby chests; Crafting_RequestRecursive plans whole"
kind: contract
area: ui-ux
topics: ["multiplayer", "crafting", "ui"]
sources: ["src/space/recipebook.cpp:Crafting_Request", "src/space/recipebook.cpp:Crafting_RequestRecursive", "src/space/hostserver.cpp", "src/engine/netproto.h:MsgCraftRequest", "src/space/gameui.cpp", "#854", "#946", "#3912"]
paths: ["src/space/recipebook.cpp", "src/space/gameui.cpp", "src/space/hostserver.cpp"]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 fact-check
status: draft
---

The crafting screens (src/space/gameui.cpp) reach crafting through two entry points in
src/space/recipebook.cpp:

- **`Crafting_Request(index, count)`** (#854): joined (the `gCraftRequest` hook set) it sends
  `MsgCraftRequest` with `useChests=true, recursive=false`. The server crafts from the player's inventory
  and pulls what is missing from the chests near the player (`ChestsNear`, src/space/hostserver.cpp) into
  the inventory, queueing a `pendingCrafts` for the rest. Not joined it crafts locally from the inventory.
- **`Crafting_RequestRecursive(index, count)`** (#946): `useChests=false, recursive=true`. The server
  plans with `CraftPlan_Make` from the carried inventory only — nearby chests are NOT counted — and
  answers "Missing items" when the plan fails. Not joined it returns false and does nothing.

`gCraftRequest` (src/space/recipebook.h, an inline std::function) is set when joining (src/space/main.cpp)
and cleared when leaving, so "joined" is exactly "the hook is non-null". Both flags ride `MsgCraftRequest`.

**Gotcha (#3912):** the screen's craftability count (`canMake`, src/space/gameui.cpp) includes carried
items plus nearby chests (`Factory::ChestContents`), so a joined UI path gated on it must use
`Crafting_Request` (the chest pull); a path that only sends `Crafting_RequestRecursive` cannot see the
chests. The recipe page's buttons go through `Crafting_RequestJoined` (gameui.cpp): the chest pull when
`canMake`, else the recursive request.

Reading the refusal: bare "Missing items for X" = the recursive plan failed, or inventory plus nearby chests could not
cover the shortfall at request time (nothing crafted). "... (the chests near you didn't have enough)" = the chest takes
were issued but the craft did not complete within 3 s. `ChestsNear` covers Chest parts on the player's nearest body within
`kChestRange` (10 m) of the host-side player's feet, skipping claimed ones of other teams.
