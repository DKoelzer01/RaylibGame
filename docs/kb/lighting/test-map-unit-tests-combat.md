---
id: lighting.test-map-unit-tests-combat
title: "Test map: unit tests for combat, creatures and projectiles"
kind: test-map
area: lighting
topics: [unit-tests, gtest, combat, creatures, projectiles]
sources: [src/space/projectiles.cpp, src/space/creatures.cpp, src/space/melee.cpp, src/space/damage.cpp, src/space/defense.cpp, src/space/ranged.cpp, src/space/combat.cpp, src/space/animals.cpp, src/space/hostserver.cpp]
paths: [src/space/projectiles.cpp, src/space/creatures.cpp, src/space/melee.cpp, src/space/damage.cpp, src/space/defense.cpp, src/space/ranged.cpp, src/space/combat.cpp, src/space/animals.cpp, src/space/hostserver.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 kbw-factcheck-5507
status: draft
---
`TEST(Suite, Name)` blocks in each file; hosted CI builds `game_tests` and runs it on PRs that change code, minus the
names in `tools/ci/known_gtest_failures.txt`. Counts on 2026-12-22; list a file's names with
`grep -E '^TEST' src/space/<file>.cpp`.

- projectiles.cpp: `Projectiles` 20 (flight, drag, sub-steps, kinds from the data file, preview path).
- creatures.cpp: `Creatures` 93, `MindDifficulty` 5 (senses, brain, move picking, personalities, squads, difficulty).
- melee.cpp: `Melee` 26 (timings, chains, cancels, stamina, sweep, weapon classes, gems, affixes, crits).
- damage.cpp: `Damage` 12 (resistance, armour, two-part hits, statuses), `Poise` 9 (stagger, parry resist).
- defense.cpp: `Defense` 5: `Shields`, `ShieldClassData`, `ParryWindow`, `MissedTapGrace`, `DoubleTap`.
- ranged.cpp: `Ranged` 12 (shot record, crit, added damage), `ShotPredictor` 3, `Launcher` 1, `Projectiles` 1.
- combat.cpp: `Combat` 34 (graves, armour, two-part hits, crits, defence XP, block and parry steps, keystones, hit
  stop), `TraumaShake` 3.
- hostserver.cpp: `HostMelee` 4 (which held copy counts, per-creature hit cooldown), `HostDefence` 2, `HostDamage` 1,
  plus other `Host*` suites outside combat. To set up a host melee hit, see lighting.recipe-combat-test-setup.
- animals.cpp: `AnimalElite` 12, `AnimalLoot` 9, `AnimalPoise` 2, `AnimalLagCompensation`, `AnimalAim`,
  `AnimalFrontHit`, `AnimalProjectiles` and other animal suites.

**Gap:** no unit test in combat.cpp or defense.cpp calls `Combat_DamageFor` during a dodge's invulnerability;
`combat/parry-dodge` covers that on the runner.
