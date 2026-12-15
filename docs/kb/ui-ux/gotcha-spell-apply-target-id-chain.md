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
SpellWorld::Apply (src/space/spellworld.cpp) is the only sender of kNetSpellFxDeliver: after SpellEffects_Run it calls SpellWorld_SendFx with target = SpellTarget.id, unconditionally. The effect handler can do nothing and leave that id on the wire. Damage (src/space/spelleffects.cpp) returns for a target that is neither Creature nor Player, and DamagePlayer returns without damage when SpellWorld_Hostile refuses the hit (pvp off, same team, claim protection) - the fx still goes out with that player's id. Reaches (src/space/spellrun.cpp) skips Apply for a target kind the token cannot find, so a creature-only token landing on a Point target sends no Deliver fx at all. Scenario reading: a received Deliver fx's target is the id Land picked; a mismatched creature id means the projectile struck a different creature, not a replication bug.
