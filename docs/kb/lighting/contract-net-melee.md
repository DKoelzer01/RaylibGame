---
id: lighting.contract-net-melee
title: Net melee: the host adjudicates every animal hit
kind: contract
area: lighting
topics: [multiplayer, melee, animals, host]
sources: [src/space/hostserver.cpp:OnAnimalHit, src/space/hostserver.cpp:StepRemotes, src/space/animals.cpp, "#360", "#359", "#329"]
paths: [src/space/hostserver.cpp, src/space/animals.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 d5cae55e
status: draft
---

A client swing at a creature arrives as gAnimalHitRequest(netId, flags, item, data); the flag bits are 1 = heavy, 2 = from behind (animals.cpp ORs (heavy ? 1 : 0) | (fromBehind ? 2 : 0)). The message itself is documented in lighting.contract-multiplayer.

Host authority (hostserver.cpp):
- OnAnimalHit gates reach: kAnimalReach = 4.5 m, with lag compensation to where the animal was.
- Rate limit: kAnimalHitCooldown = 0.25 s, keyed per session AND per creature (lastAnimalHit is keyed on session and netId); a refused hit increments animalHitsRefused. (#329 said per session only; on staging it is per creature.)
- The host applies the damage itself: Weapon_HitEvent(held, heldData, flags & 1, flags & 2, crit stats). A client never decides its own hit.

StepRemotes runs every server step: each joined player's Player is simulated against the world with SimDt(), so the host holds a local avatar for every remote player.
