---
id: core.gotcha-sim-vs-wall-time
title: "A scenario's sim time is not wall time: wait on state, never on the clock"
kind: gotcha
area: core
areas: [core, ui-ux]
topics: [tests, scenarios, time, runner]
sources: [src/space/scenario.h:ScenarioCtx::waitingForWall, src/space/scenario.h:ScenarioDef::realTime, tools/ci/static_checks.sh, tools/ci/wall_clock_check.sh, "docs/notes/testing.md Deadlines are sim time", "docs/notes/incidents.md Recurring patterns 1", "#2119", "#2335", "#1431", "src/space/main.cpp:main", "#4058"]
paths: [src/space/scenario.h, src/space/scenario.cpp, tools/ci/wall_clock_check.sh, src/space/main.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
Symptom: a scenario passes on this PC and times out, or checks too early, on the runner or under no-render.

Cause: scenarios run with a fixed 1/60 s frame time. Without drawing the sim runs 40-50x wall time (testing.md, scenario.h); a
loaded machine runs it slower. Work on other threads (sockets, the factory's 20 Hz thread, the audio device) advances
with the wall clock, not with sim time.

What to do:
- A step waits on **state** (`WorldIdle()`, a count reached) with a deadline in sim seconds; the harness pauses the
  deadline while the world streams or a loading screen runs.
- A step that waits on wall-clock work calls `c.waitingForWall("what")`; `s.realTime = true` does it for every step.
- Never read `GetTime()`, `std::chrono` or `c.wall` to decide a wait: static check 11 refuses it in tests/scenarios
  without a `wall-clock: <why>` comment.

**The two benches that did move to sim time.** In src/space/main.cpp, `--test-fall` and `--test-two-players` reuse one timer variable (`fallStart`, `twoStart`) across phases: phase 1 is assigned and compared with `GetTime()`, phase 2 with `SimTime()`. Changing the clock of one phase means changing its assignment and every comparison together, or the difference is meaningless and the grace period vanishes (#4058).
