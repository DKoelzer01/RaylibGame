---
id: ui-ux.invariant-pierce-bookkeeping
title: "Pierce bookkeeping: a bolt with pierceLeft above 0 strikes each creature at most once"
kind: invariant
area: ui-ux
topics: [spells, projectiles, creatures, scenarios]
sources: ["src/space/projectiles.cpp:Tell", "src/space/projectiles.cpp:Projectiles_Step", "src/space/spellcarriers.cpp:OnShotEvent", "src/space/spellcarriers.cpp:SpellCarriers_Spawn", "src/space/spellhost.cpp", "tests/scenarios/combat_pierce_netid.cpp", "#2899", "#3558"]
paths: [src/space/projectiles.cpp, src/space/projectiles.h, src/space/spellcarriers.cpp, tests/scenarios/combat_pierce_netid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-space-cards-3893zr
status: draft
---
A creature hit is decided by Animals_SegmentHit against the animal's capsule (geometry: lighting.creature-hit-capsule; the spell_bolt row of resources/data/projectiles.txt has radius 0.1 m, its 0.3 is the gravity multiplier). Tell copies p.s.pierce into ProjHit::pierceLeft (src/space/projectiles.cpp). Listener 1 (OnShotEvent, src/space/spellcarriers.cpp) returns ProjNext::Continue on a creature hit with pierceLeft > 0 and reports CarrierEnd::Pass. Projectiles_Step then pushes the creature's net id - read before the listener may kill it (#3558) - onto p.passed and decrements p.s.pierce; a creature whose net id is already in p.passed is skipped, so one bolt strikes each creature at most once. SpellCarriers_Spawn clamps pierce to 0..8. Scenario pattern: combat/pierce-netid (two hornhides 5 m apart, pierce-2 bolt, gravityScale 0); host-side unit test SpellHost.PierceStrikesAndFliesOn (src/space/spellhost.cpp).
