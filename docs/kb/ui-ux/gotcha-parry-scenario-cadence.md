---
id: ui-ux.gotcha-parry-scenario-cadence
title: Scripted combat scenarios: tap spam degrades the parry window; knockback moves the player out of reach
kind: gotcha
area: ui-ux
topics: ["combat", "parry", "scenarios"]
sources: ["src/space/combat.cpp", "src/engine/player.cpp", "src/space/animals.cpp", "tests/scenarios/net_parry_stagger.cpp"]
paths: ["src/space/combat.cpp", "src/engine/player.cpp", "src/space/animals.cpp"]
confidence: code-verified
verified: 2026-12-13 59939ba6 UI/UX
status: draft
---

A scripted combat scenario sees fewer strikes than it asked for when it ignores two mechanics:

**Tap-spam degradation (combat.cpp).** Parry taps inside the repeat window count as spam: the survival fields lastParryTapAt/parrySpam (survival.h) count consecutive taps (only a tap that opens a window refreshes lastParryTapAt), and the effective window shrinks by ParryTapScale — the per-tap factor kRepeatTapFactor raised to the spam count, clamped at the floor kRepeatTapFloor, applied to the base window kRepeatTapWindow. A loop that taps every frame degrades to the floor quickly; per-tap assertions must space taps beyond the window or account for the degradation. The count resets once the scaled window elapses.

**Knockback (combat.cpp, engine/player.cpp).** A hit adds knockback to the victim: pendingPush gains the away direction scaled by the push plus an upward kKnockLift (combat.cpp); the player's update turns pendingPush into velocity and zeroes it (engine/player.cpp). A knocked-back player leaves the creature's reach, so later scripted strikes miss until the player is repositioned.

**Strike gate (animals.cpp).** A creature strikes only when its hunt distance is under reach plus a small margin and the target is in front — distance and facing, not proximity alone.

**Scenario pattern.** Re-pin near the player's current position every frame with Animals_TestPin: tests/scenarios/net_parry_stagger.cpp re-pins near the player because a landed ram throws him metres away; tests/scenarios/combat_melee.cpp and tests/scenarios/combat_throw.cpp pin every frame the same way.
