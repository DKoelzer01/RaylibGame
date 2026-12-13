---
id: lighting.recipe-knockback-push-delta
title: Capture the knockback one hit applied: pendingPush before and after Combat_DamageFor
kind: recipe
area: lighting
topics: [combat, multiplayer, knockback]
sources: [src/space/combat.cpp:Combat_DamageFor, src/engine/player.h:pendingPush, src/space/netclient.cpp:NetClient_ApplyHitFx, "#3907"]
paths: [src/space/combat.cpp, src/engine/player.h, src/engine/player.cpp, src/space/netclient.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 8d1bcd14 Lighting and Graphics
status: draft
---
**Recipe (#3907).** `Combat_DamageFor` writes knockback into the victim's `Player::pendingPush` (src/space/combat.cpp): away from the source, scaled by the hit's push, plus a lift along `p.up`; a blocked hit scales the push, a dodged or parried hit returns before it, and nothing is written without a source or while `p.flyMode`. The player step consumes `pendingPush` and zeroes it (src/engine/player.cpp), so to measure what one hit added: read `pl.pendingPush` before the call, `Vector3Subtract` after. The host's `gAnimalDamageRemote` lambda (src/space/hostserver.cpp) does exactly this and sends the delta in the `MsgDamage`. Units: m/s, world space.

**Client side.** `NetClient_ApplyHitFx` (src/space/netclient.cpp) re-adds the `MsgDamage` knock vector (`knockX/Y/Z`) along `dirToWorld` (normalised, rescaled by the length); a parry or dodge carries no push because the host measured a zero delta. Related: lighting.combat-damage, lighting.gotcha-animal-bite-wire.
