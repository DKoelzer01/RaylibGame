---
id: ui-ux.gotcha-spell-apply-target-id-chain
title: A received Deliver fx's target is the id Land picked, sent even when the effect did nothing
kind: gotcha
area: ui-ux
topics: [spells, magic, netcode, protocol]
sources: ["#3893", src/space/spellworld.cpp:SpellWorld::Apply, src/space/spelleffects.cpp:Damage, src/space/spellrun.cpp:Reaches]
paths: [src/space/spellworld.cpp, src/space/spelleffects.cpp, src/space/spellrun.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-uiux-cards-3893l
status: draft
---
SpellWorld::Apply (src/space/spellworld.cpp) sends kNetSpellFxDeliver: after SpellEffects_Run it calls SpellWorld_SendFx with target = SpellTarget.id, whatever the effects did, so the id goes on the wire even when the effect did nothing. Damage (src/space/spelleffects.cpp) returns for a target that is neither Creature nor Player. DamagePlayer returns without damage when SpellWorld_Hostile refuses the hit (pvp off, same team, claim protection), and the fx still goes out with that player's id for a token whose finds include players, since Reaches (src/space/spellrun.cpp) passes player targets to such a token. Reaches skips Apply for a target kind the token does not find, so a creature-only token landing on a Point target sends no Deliver fx. Scenario reading: a received Deliver fx's target is the id Land picked, the target the bolt met.
