---
id: ui-ux.gotcha-sim-deadline-vs-wall-work
title: A step deadline is sim time; wall-clock work needs waitingForWall or realTime
kind: gotcha
area: ui-ux
topics: [scenarios, testing, runner, flaky]
sources: [src/space/scenario.h, "docs/notes/testing.md", "#1972", "#2119", "#2335", "#2273", tools/ci/wall_clock_check.sh]
paths: [src/space/scenario.h, src/space/scenario.cpp, tools/ci/wall_clock_check.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
**Symptom:** a scenario passes on this PC and fails on the runner or in no-render runs with a step deadline, typically a net join, a craft queue, a loading hold or a once-a-second log line (#1972, #2273).

**Cause:** `ScenarioStep::deadline` counts sim seconds (`c.clock`, which also stops during streaming). Headless runs step the sim 30-50x faster than real time (#1972), so work that takes wall time (sockets, loading, shader compiles) is still running when the sim deadline passes.

**Do:** inside the waiting step call `c.waitingForWall("what")` (stops the step's clock while it waits, #2119/#2335), or set `s.realTime = true` for a scenario that is wall-clock by nature (net joins, `ui/trace-log`). Never time with `GetTime()`, `std::chrono` or `c.wall`: static check 11 (`tools/ci/wall_clock_check.sh`) refuses them in `tests/scenarios` without a `wall-clock: <why>` comment. Scenario `harness/held-deadline` guards both mechanisms. A harness-wide change runs the full set 3 times in the sandbox.
