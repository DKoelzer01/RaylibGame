---
id: space.subsystem-settlement-rooms
title: Settlement_FindRooms derives rooms by flood fill: sealing rules, the furniture table and role scoring
kind: subsystem
area: space
topics: [settlement, rooms, parts, ui]
sources: [src/space/settlementrooms.h:Settlement_FindRooms, src/space/settlementrooms.h:SettlementRole, src/space/settlementrooms.cpp, "#580", "#588"]
paths: [src/space/settlementrooms.h, src/space/settlementrooms.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 879ace52 p2-122
status: draft
---
**What it is.** `Settlement_FindRooms` (`src/space/settlementrooms.h`, header-only inline; the SettlementRooms test suite lives in settlementrooms.cpp) derives rooms from placed parts. Rooms are computed on demand: never saved, no network change.

**Finding a room.** Flood-fill 6-connected from the outside corner of the occupied box grown by one cell, using a stack. A connected set that does not seal and has at least one door cell on its boundary yields a `SettlementRoom{members, cells, seed, doors, role, furniture[kRoleCount]}`. Sealing: a `Gate` or any `IsHatchType` part always seals, open or shut; otherwise a part seals when `shape.full && !PartPassesAir && damage < 1.0`. A roomless, roofless, holed or wall-destroyed box yields no rooms.

**Roles and furniture.** `SettlementRole{kRoleNone = 0, kRoleBedroom, kRoleWorkshop, kRoleKitchen, kRoleLibrary, kRoleStorage, kRoleCount}`; there is no council role. The `kFurniture` table: Bed -> bedroom; Anvil, Kiln, Bloomery, ForgeHammer -> workshop; Cauldron, Campfire -> kitchen (they stand in until a Table part exists); ResearchTable -> library; Chest -> storage. Furniture counts per distinct placed part instance: the scan breaks after the first `kFurniture` match, so a part counts once per role, and two Seat parts count 2. Furniture cells seal but count via face neighbours of members. A room's role is the strictly largest count; a tie keeps the earlier enum/table order.
