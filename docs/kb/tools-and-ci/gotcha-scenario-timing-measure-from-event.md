---
id: tools-and-ci.gotcha-scenario-timing-measure-from-event
title: "Scenario timing assertions measure from the event moment (c.T - eventAt), not the step start"
kind: gotcha
area: tools-and-ci
topics: [scenarios, timing, creatures]
sources: [src/space/scenario.h:ScenarioCtx, src/space/creatures.cpp:kTargetMemSearch, src/space/creatures.cpp:Brain_Step, src/space/animals.cpp:Animals_Update, tests/scenarios/audio_directions.cpp, tests/scenarios/creatures_scavenger.cpp, "ui-ux.gotcha-scenario-clock-restarts-per-step", "#3689", "kb proposal #1824"]
paths: [tests/scenarios/, src/space/creatures.cpp, src/space/animals.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-18 ed500e70 lw26-kb-tci-cards-r145
status: draft
---
Symptom: a scenario duration assertion fails although the behaviour is correct. Cause: the world-side timer starts when the behaviour fires, not when the step began - e.g. the creature memory-search timer kTargetMemSearch = 20.0 s is set in src/space/creatures.cpp:Brain_Step when the mood fires, and the first mind decision can be delayed by the #3689 round-robin scheduler (src/space/animals.cpp:Animals_Update) under its ms budget in a populated world. `c.t` (sim s since the step began, src/space/scenario.h:ScenarioCtx) includes that pre-fire wait.

Do: record the event moment as `c.T` (scenario sim time) when the step observes the transition, assert `c.T - eventAt` against the expected duration with a generous tolerance (+/-6 s on a 20 s timer in the observed case), and avoid tight distance pins at event onset - track margins instead (min-distance pattern in tests/scenarios/creatures_scavenger.cpp, event-moment pattern in tests/scenarios/audio_directions.cpp). Per-step clock resets: ui-ux.gotcha-scenario-clock-restarts-per-step.
