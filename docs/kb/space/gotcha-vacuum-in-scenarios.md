---
id: space.gotcha-vacuum-in-scenarios
title: A scenario player on Luna or in orbit takes vacuum damage after 60 s
kind: gotcha
area: space
topics: [scenarios, survival, vacuum, runner]
sources: [src/space/survival.cpp:Survival_StepFor, tests/scenarios/space_luna_walk.cpp, "#2751", "docs/notes/incidents.md#Recurring patterns"]
paths: [src/space/survival.cpp, tests/scenarios/space_luna_walk.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 46de9de1 coordinator-15 kbs2
status: reviewed
---
**Symptom (#2751):** `space/luna-walk` failed on the runner with "the player died or was respawned (deaths 0 -> 1,
last harm 'vacuum', vacuum 87 s)".

**Cause:** outside air a suit without the vacuum rating holds 60 s, then loses 4 health a second
(`Survival_StepFor`). On the runner the wait to land (a slow terrain build) ran past 60 s of sim time.

**Fix (test only):** the scenario's `KeepAlive()` resets the vacuum clock and tops up oxygen in its landing, jump and
pour steps; it tests gravity and water, not the suit.

**Rule for new space scenarios:** on an airless body or in orbit, either keep the player aboard a rocket
(`Rocket_Boarded()` stops the local player's vacuum clock), or top up as luna-walk does. Check "is the
player alive" before blaming the feature (incidents.md, recurring pattern 1).
