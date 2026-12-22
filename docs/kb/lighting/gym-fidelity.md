---
id: lighting.gym-fidelity
title: "Gym fidelity (#3245): poise, facing, feint bait and the group arena"
kind: subsystem
area: lighting
topics: [combat, gym, creatures]
sources: [src/space/spar.cpp:Gym_RunFight, src/space/spar.cpp:Gym_HitBeast, src/space/spar.cpp:Spar_Think, src/space/spar.h:GymConfig, src/space/creatures.cpp:Brain_Step, src/space/creatures.cpp:Brain_Moves, "#3245"]
paths: [src/space/spar.cpp, src/space/spar.h, src/space/creatures.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 83a98d1e kb-review-3893
status: draft
---
The headless gym (src/space/spar.h/.cpp) carries four fidelity systems; `GymConfig::legacy` (`--gym-legacy`) turns off poise and stagger, facing (and the sweep arc) and feint bait for A/B; the group arena is set by `GymConfig::group` whatever `legacy` says.

**Poise, bot side:** `Spar_Receive` wears `SparBot::poise`; a stagger sets `SparBot::interrupt`, and `Spar_Apply` breaks the wind-up unless it has hyper-armour. **Creature side:** `Gym_HitBeast` wears the beast's poise; a stagger cancels its motor, and poise damage scaling makes the first hit on a staggered creature x1.5.

**Facing:** `SparBot::heading` turns at `SparPolicy::turnRate` (`Spar_Turn`); `Spar_Faces` gates the shield by its arc; the bot sees a wind-up only within +-visionDeg.

**Feint bait:** a creature's feint breaks off at `mt.feintBreak` x wind length and sets a gap of `feintGap` (`Brain_Moves`, called by `Brain_Step`). `Spar_Think` drops a plan once the wind-up is no longer visible, so only answers already begun are baited.

**Group arena:** `GymConfig::group` > 1 puts that many of the creature in one fight (3 = a Scavenger group, thrower first).

**Counters (`GymFight`):** botStaggers, creatureStaggers, windsBroken, feints, feintsBaited, baitPaid, stones, stoneHits, left, peakBusy.

**Tests:** `TEST(GymFidelity, ...)` in spar.cpp; scenario `combat/gym-facing` (tests/scenarios/combat_gym_facing.cpp).
