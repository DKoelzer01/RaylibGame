---
id: lighting.gotcha-animal-bite-wire
title: Animal damage to a joined client rides one host lambda, not a send function
kind: gotcha
area: lighting
topics: [combat, multiplayer, animals]
sources: [src/space/hostserver.cpp:SetAnimalTargets, src/space/animals.h:gAnimalDamageRemote, "#3907", "#4021", "#3433"]
paths: [src/space/hostserver.cpp, src/space/animals.cpp, src/space/animals.h]
confidence: code-verified
supersedes: []
verified: 2026-12-13 8d1bcd14 Lighting and Graphics
status: draft
---
**The wire path.** A joined client sees an animal's bite through one hook: `gAnimalDamageRemote` (src/space/animals.h, an inline `std::function<RemoteHit(uint32_t session, const DamageEvent&)>`), installed once by the host as a lambda in `SetAnimalTargets` (src/space/hostserver.cpp, guarded by `if (!gAnimalDamageRemote)`). There is no standalone "send animal damage" function: animals.cpp, spelleffects.cpp and the test hook all go through it, so to change what clients see for animal bites edit that lambda.

**Inside the lambda.** It finds the session in `remotes` (empty `RemoteHit{}` when unknown), snapshots `pl.pendingPush`, calls `Combat_DamageFor`, and takes the push delta (#3907). The wire part sits behind `if (!conn || !pl.nearest) return rh;`: `Host_DamageMsgFeedback(e, dr, *pl.nearest, pushDelta)` builds the `MsgDamage`, its status byte goes only when `rh.dealt > 0.0f` (#4021), and one `SendMsg` carries it. A parry staggers the creature and pays the remote defence XP (#3433).

**The kind.** `e.kind = (cs ? cs->bite : s.night) ? DamageKind::Bite : DamageKind::Melee` (src/space/animals.cpp): a spec'd creature uses its spec's bite kind; a plain animal bites only while its night flag is set.
