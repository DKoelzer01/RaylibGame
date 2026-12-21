---
id: lighting.gotcha-hit-feel-state
title: Hit-stop timing lives in combat.cpp; kHitStop is dead and no per-hit damage value is recorded
kind: gotcha
area: lighting
topics: [combat, hit-feel, survival-state]
sources: [src/space/melee.h:MeleeTune, src/space/combat.cpp:Combat_HitStop, src/space/survival.h:SurvivalState, "#1216", "#3684"]
paths: [src/space/melee.h, src/space/combat.cpp, src/space/survival.h]
confidence: code-verified
supersedes: []
verified: 2026-12-12 af46558e kbcards-lighting-3
status: draft
---
**MeleeTune::kHitStop (melee.h, 0.07 s) has no readers on staging**: the view's hit-stop length is combat.cpp's own constant in the hit-feel block, kHitStopTime = 0.07 s with kShakeTime = 0.3 s. Editing melee.h changes nothing.

**No per-hit damage-dealt value is recorded.** SurvivalState keeps lastHitAt, lastDealtAt and lastHitStrength only: lastDealtAt is a timestamp set by both the melee path (animals.cpp MeleeFrame) and the ranged path (ranged.cpp), despite its comment saying melee; lastHitStrength is the hit-taken side. A damage-scaled effect can only stand in with the held weapon's Weapon_BaseDamage; true per-hit damage needs a new recorded field or the server hit event.
