---
id: water.gotcha-fluid-time-on-runner
title: Fluid tests fail on the runner when they measure in sim seconds or wall time
kind: gotcha
area: water
topics: [tests, runner, scenarios, timing]
sources: ["docs/notes/testing.md", "docs/notes/incidents.md Recurring patterns 1", src/engine/fluid.cpp:TicksDue, tools/ci/known_failures.txt, "#1431", "#1447", "#1835", "#2631", "#2243"]
paths: [tests/scenarios, tools/ci/known_failures.txt, tools/ci/nightly_scenarios.txt]
confidence: doc-derived
supersedes: []
verified: 2026-12-22 dd25b264 kbpilot-w1
status: reviewed
---
Symptom: a fluid scenario is red on the deweyserver runner and green on this PC, or reads different numbers run to run.

Cause: when #1447 was filed the runner's fluid step was far slower than on this PC (#1447, then a GPU fluid step at ~150 ms a
tick; the GPU step has since been deleted, #4907, so the fluid step is CPU only and this cause is historical; the
CPU tick time on the runner is not re-measured here): the
water ran at 25-70% of sim time when measured, and the speed varies between runs). A check after "N sim
seconds" or a wall deadline sees water that has had far fewer steps than on this PC, or times out first.

What to do:
- Measure in **fluid time**: count ticks (`Fluid::GetStats().ticks`) or wait on a state (`Fluid::Asleep()`), not on
  seconds (#1431, #1835: issue texts not re-read). The idiom (`tests/scenarios/fluid_pour_dry.cpp`): keep `tick0`,
  fluid seconds = `(ticks - tick0) * 0.025` (`ticks` counts jobs: a catch-up job of up to 8 ticks counts once, so this
  can read low). Give the step far more sim time than the fluid time wanted (`fluid_pour_dry.cpp`: 720 s for 480 s;
  `fluid_luna_pour.cpp`: 240 s for 10 s, fluid time at ~0.1 x sim on the headless CPU kernel) and a matching `timeout`.
- Never read the wall clock in a scenario: static check 11 (`tools/ci/wall_clock_check.sh`) refuses `GetTime()` and
  the like (docs/notes/testing.md).
- Before filing a game bug, read `scenario_history(name)`.
- Known today: `fluid/flow` "the water went to sleep" is a known failure on the runner (#2631 (fluid/flow sleep check on the
  runner); read the current pass rate in `tools/ci/known_failures.txt`); `fluid/flow-meter` and `fluid/pond` are
  local-only (#1447) and not lines in that file, so a red run of either is not already known.
