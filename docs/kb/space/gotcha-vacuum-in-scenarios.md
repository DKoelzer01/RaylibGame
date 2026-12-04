---
id: space.gotcha-vacuum-in-scenarios
title: A scenario player on Luna or in orbit dies of vacuum after 60 s
kind: gotcha
area: space
topics: [scenarios, survival, vacuum, runner]
sources: [src/space/survival.cpp:Survival_StepFor, tests/scenarios/space_luna_walk.cpp, "#2751", "docs/notes/incidents.md#Recurring patterns"]
paths: [src/space/survival.cpp, tests/scenarios/space_luna_walk.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 e4296734 space-verify
status: draft
---
**Symptom (#2751):** `space/luna-walk` failed on the runner (0 of 20 passes since 2026-11-28, says the scenario's
comment) with "the player died or was respawned (last harm
'vacuum', vacuum 87 s)". It never failed on the PC.

**Cause:** outside air a suit without the vacuum rating holds 60 s, then loses 4 health a second
(`Survival_StepFor`). The runner builds terrain slowly, so the wait for land ran past 60 s of sim time.

**Fix (test only):** the scenario's `KeepAlive()` tops up the vacuum clock and oxygen each step; it tests gravity and
water, not the suit.

**Rule for new space scenarios:** on an airless body or in orbit, either keep the player aboard a rocket
(`Rocket_Boarded()` stops the vacuum clock), inside a sealed station room, or top up as luna-walk does. Check "is the
player alive" before blaming the feature (incidents.md, recurring pattern 1).
