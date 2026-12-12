---
id: ui-ux.recipe-joined-parry
title: Making a joined player parry in an in-process net scenario
kind: recipe
area: ui-ux
topics: [combat, parry, shields, hostserver, scenarios]
sources: ["src/space/hostserver.h:71-84", "src/space/hostserver.cpp:3353-3354", "src/space/defense.h:24", "src/space/defense.cpp:17-19", "src/space/defense.cpp:42-53", "src/space/defense.cpp:73-86", "src/space/combat.cpp:40", "src/space/combat.cpp:98", "src/space/combat.cpp:107", "src/space/survival.h:93"]
paths: [src/space/hostserver.h, src/space/hostserver.cpp, src/space/defense.h, src/space/defense.cpp, src/space/combat.cpp, src/space/survival.h]
confidence: code-verified
supersedes: []
verified: 2026-12-12 2bb2ac99 kb-ui-core-followup-build
status: draft
---
To make a joined (in-process) player parry in a net scenario:

1. **A shield item in the held hand.** `Shield_Of` (src/space/defense.cpp:42-48) maps the item id: it contains "buckler" -> buckler, "tower_shield" -> tower, any other "shield" (not "heat_shield") -> the round shield. The round shield stops 75% within a 60 deg half-arc with a 0.33 s parry window (defense.cpp:18, kRound).
2. **Hold the secondary action.** `Host_BlocksWith` (src/space/hostserver.cpp:3353) reports a block when the held bits carry `Act::Secondary` and the held item is not a foci (`Foci_Find(heldItem) < 0`).
3. **Raise inside the window.** `Parry_InWindow` (defense.cpp:50-53) is true for `0 <= now - blockStartedAt <= parryWindow + 1e-6`. The window is `kParryBaseWindow` (0.22 s, defense.h:24) x the class multiplier in resources/data/shield_classes.txt (buckler 2.5 -> 0.55 s, round 1.5 -> 0.33 s, tower 0.0 -> block only; TEST(Defense, ShieldClassData) defense.cpp:73-86). A tower shield gets `shieldParryWindow = 0.0f` (combat.cpp:98).
4. **Recovery gates the next parry.** After a parry, `sv.parryReadyAt = now + sv.shieldParryWindow + kParryRecovery` with `kParryRecovery = 0.4` s (combat.cpp:40, combat.cpp:107).

The joined client's state comes from `Host_SpellCaster(uint32_t session, HostSpellCaster& out)` (hostserver.h:84, def hostserver.cpp:3354); the struct (hostserver.h:71-83) carries `magic`, `survival`, `inventory`, `player`, `team`, `conn`, `held`, `heldData`, `body`, `feet`, `scale`, `forwardLocal`.

Gotcha: `SurvivalState`'s struct default is `shieldParryWindow = 0.15f` (src/space/survival.h:93) - `Combat_Step` overwrites it from the shield spec, so a test that reads the field before a combat step sees 0.15 s, not the class value. Seed time relative to `GetTime()` in these tests (core.gotcha-headless-gettime); e.g. TEST(HostMelee, TheHitCooldownIsPerCreature) (hostserver.cpp:4097) seeds at `GetTime() - 1000.0`.

Related: ui-ux.gotcha-inprocess-clients, lighting.recipe-combat-test-setup.
