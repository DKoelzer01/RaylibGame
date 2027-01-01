---
id: lighting.gotcha-hit-feel-state
title: "Hit feel: the last-hit fields in SurvivalState, hit-stop length and camera trauma"
kind: subsystem
area: lighting
topics: [combat, hit-feel, survival-state]
sources: [src/space/survival.h:SurvivalState, src/space/combat.cpp:Combat_DamageFor, src/space/combat.cpp:Combat_HitStop, src/space/combat.cpp:Combat_ShakeCamera, src/space/netclient.cpp, "#1216", "#3684", "#3758"]
paths: [src/space/survival.h, src/space/combat.cpp, src/space/melee.cpp, src/space/melee.h, src/space/netclient.cpp, src/space/animals.cpp, src/space/ranged.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 83a98d1e kb-review-3893
status: draft
---
**Hit taken.** `SurvivalState::lastHitAt` (sim time) and `lastHitStrength` (0..1, 20 damage = 1) are set only when a hit lands (`Combat_DamageFor`; a parried or dodged hit returns first). A joined client sets both from its damage message (netclient.cpp), so non-combat consumers (audio, HUD) see local hits on host and client: keep the last seen `lastHitAt` and act when it advances. `hitDamageTaken` is a running total, not per hit.

**Hit dealt.** `lastDealtAt` is set by melee and ranged hits (its comment says melee). `lastDealtDamage` (runtime only; -1 none recorded, 0 fully resisted) is what was dealt; a replicated client records its predicted melee total.

**Hit-stop** (`Combat_HitStop`, the view only; off under Reduce motion). `HitStopSeconds` = 40 ms + 2 ms per damage point + 15 ms per held kg, clamped 40-160 ms, times a factor chosen by `settings.hitStop`, an index 0..3 (default 2) with factors 0 (Off), 0.5, 1, 1.5. All GUESS. A hit dealt uses `lastDealtDamage`, else `Weapon_BaseDamage` of the held item; a hit taken uses strength x 20 and mass 0. Empty hands with no record give 2 damage and 0.5 kg = 51.5 ms at Normal, not the 40 ms floor: pick test times from the formula.

**Camera shake** is a trauma model (`TraumaShake`, `Combat_ShakeCamera`): only a hit taken adds `lastHitStrength`, trauma decays 1.4 per s, amplitude is trauma squared x 0.010 rad x the `settings.shakeIntensity` scale.

**Dead constant.** `MeleeTune::kHitStop` (melee.h) has no readers: editing it changes nothing.
