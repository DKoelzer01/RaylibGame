---
id: lighting.contract-loot-ownership
title: Who gets a kill's drops: credited hitter, departed hitter, dedicated server
kind: contract
area: lighting
topics: [loot, multiplayer, creatures]
sources: [src/space/animals.cpp:KillBy, src/space/animals.cpp:DropPileAt, src/space/hostserver.cpp:CreditKill, "#3474", "#3515"]
paths: [src/space/animals.cpp, src/space/hostserver.cpp, src/space/animals.h]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
**Credit.** An animal remembers its last hitter: `Animal::hitSession` (a joined player) or `hitLocal` (the host's own player), set in `Animals_HitNetEvent` / `Animals_Hit`. Effect deaths (burn, bleed, poison) and blast kills end in `animals.cpp:KillBy(i, session)`. A Volatile elite's blast carries the volatile's hitter (`Blast::hitSession/hitLocal`); no hitter = ground pile.

**KillBy cases.**
1. session != 0 and `gAnimalKillCredit` set: `Kill(i, &drops, false, session, level, &gear)` collects drops and rolled gear, then `hostserver.cpp:CreditKill(session, netId, drops, gear)`. It returns false when the session is gone (the hitter LEFT, #3515): nothing credited, and `KillBy` calls `DropPileAt(body, pos, name, drops, gear)` = one `Combat_DropFor` pile per stack at the creature's saved body/pos, owned by `gAnimalSessionName(session)` ("" for an unknown session = an unowned pile anyone can take). Body and pos are copied BEFORE `Kill` (a kill removes the animal).
2. session == 0 on a headless process and !hitLocal (dedicated server, no hitter): `Kill(i, nullptr, true)` (toGround): every drop, gear roll and a thief's items become unowned piles. Before #3515 they went to the host's own player, which a dedicated server lacks, so were lost. toGround skips quest counts and uses combat level 0.
3. Otherwise plain `Kill(i)`: loot goes to the local inventory (gear overflow: `Combat_Drop`).

**CreditKill overflow.** Gear that does not fit becomes a pile owned by the session's name at the netState feet (`DropOverflowGear`), else a chat line "Your bag is full...". The team count "slain" fires first, even for a departed session. Seeded gear rolls are unchanged (key `kill:<netId>`, player id; `lighting.gear-loot-rolls`).

Tests (animals.cpp): `AnimalLoot.*` (DepartedHitterMakesAPile, DepartedHitterUnknownNameMakesAnUnownedPile, DedicatedServerNoHitterMakesAPile), `HostLoot.*`.

**Kill drop gotchas (#3555).** `Kill(i, dropsTo, toGround, player, combatLevel, gearTo)` (animals.cpp) pushes every species loot entry ({id, n}) into dropsTo whenever dropsTo is set - a thornback kill always puts raw_meat and hide there - so a test never asserts drops.empty(); it asserts the absence of the id under test. A thief's carried slot is routed like gear: with gearTo (a std::vector of InvSlot) the slot is pushed whole, the only server path that keeps its data and heat; dropsTo itself carries an id and a count only. A local kill goes to inventory.addInstance(id, data, heat), and when no cell is free Combat_Drop(LocalSession(), st) runs; in the RAYLIBGAME_UNIT_TESTS tier gLocal.player.nearest is null, so Combat_Drop silently returns false with no grave - assert inventory state (no cell's centi changed, findInstance still -1), never Combat_GraveList.
