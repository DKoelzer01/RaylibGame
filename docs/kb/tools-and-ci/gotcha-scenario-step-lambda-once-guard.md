---
id: tools-and-ci.gotcha-scenario-step-lambda-once-guard
title: "Scenario step lambdas run every frame: guard one-shot actions (spawn, teleport) with a bool"
kind: gotcha
area: tools-and-ci
topics: [scenarios, creatures, harness]
sources: [src/space/scenario.cpp, src/space/animals.cpp, tests/scenarios/creatures_scavenger.cpp, tests/scenarios/build_multiblock_ghost.cpp, tests/scenarios/ui_spell_keyboard.cpp, "core.recipe-scenario", "#3268", "kb proposal #1823"]
paths: [tests/scenarios/, src/space/scenario.cpp, src/space/animals.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-18 ed500e70 lw26-kb-tci-cards-r145
status: draft
---
A scenario step lambda is called every sim frame until it returns true (the run loop in src/space/scenario.cpp calls `st.run(c)`). A one-shot action written before a wait repeats every frame: an Animals_Spawn before `c.waitingFor(mood)` spawns a creature each frame until the deadline (#3268: hundreds over a 25 s chase). A swarm can also kill the player, after which the wait can never succeed: the player target's vulnerable flag is `!survival.dead && !player.flyMode && !Rocket_Boarded()` (src/space/animals.cpp), and Animals_Update skips non-vulnerable targets in hunter pick and the hostile threat branch.

Rules: (1) guard one-shots (Animals_Spawn, player.placeAt) with a `static bool done` (tests/scenarios/build_multiblock_ghost.cpp) or a phase counter (tests/scenarios/ui_spell_keyboard.cpp); (2) pin survival.health every frame in combat steps (tests/scenarios/creatures_scavenger.cpp); (3) settle steps wait for `c.T >= 1.0 && WorldIdle()` before spawning the player (core.recipe-scenario).
