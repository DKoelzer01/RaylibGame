---
id: space.subsystem-settlement-rooms
title: "Settlement_FindRooms derives rooms by flood fill: sealing rules, the furniture table and role scoring"
kind: subsystem
area: space
topics: [settlement, rooms, parts, ui]
sources: [src/space/settlementrooms.h:Settlement_FindRooms, src/space/settlementrooms.h:SettlementRole, src/space/settlementrooms.cpp, "#580", "#588", "#3775"]
paths: [src/space/settlementrooms.h, src/space/settlementrooms.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 coordinator-15 kbpilot
status: draft
---
**What it is.** `Settlement_FindRooms` (`src/space/settlementrooms.h`, header-only inline; the SettlementRooms test suite lives in settlementrooms.cpp) derives rooms from placed parts. Rooms are computed on demand: never saved, no network change. Game code calls `Settlement_Rooms` (settlementrooms.cpp, main thread): one per-plot cache for civ milestones, settler needs and the outlines; a scan box over `kSettlementSyncCells` is copied and scanned on a `WorldJobs` job, and the last finished result is returned meanwhile, with `upToDate` false when the plot has changed since; milestones count up-to-date results only (#5611).

**Finding a room.** Flood-fill 6-connected from the outside corner of the occupied box grown by one cell, using a stack. A connected set that does not seal and has at least one door cell on its boundary yields a `SettlementRoom{members, cells, seed, doors, role, furniture[kRoleCount]}`. Sealing: a `Gate` or any `IsHatchType` part always seals, open or shut; otherwise a part seals when `shape.full && !PartPassesAir && damage < 1.0`. A roomless, roofless, holed or wall-destroyed box yields no rooms.

**Roles and furniture.** `SettlementRole{kRoleNone = 0, kRoleBedroom, kRoleWorkshop, kRoleKitchen, kRoleLibrary, kRoleStorage, kRoleCouncil, kRoleCount}`. The `kFurniture` table: Bed -> bedroom; Anvil, Kiln, Bloomery, ForgeHammer -> workshop; Cauldron, Campfire -> kitchen; ResearchTable -> library; Chest -> storage; Table -> kitchen, Bench -> workshop, Shelf -> library, Seat -> council (#3775 appended). A part counts once (the scan breaks after the first `kFurniture` match), so two Seat parts count 2 toward council; furniture is taken from member cells and their face neighbours: a full-cell piece seals and counts as a neighbour; a `Campfire` is not full, so its cells are members. A room's role is the strictly largest count; a tie keeps the earlier enum/table order.
