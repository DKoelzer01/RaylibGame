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
verified: 2026-12-04 fa7f157d water-session
status: reviewed
---
Symptom: a fluid scenario is red on the deweyserver runner and green on this PC, or reads different numbers run to run.

Cause: the runner's GPU fluid step is ~35x slower (#1447). A check after "N sim
seconds" or a wall deadline sees water that has had far fewer steps than on this PC, or times out first.

What to do:
- Measure in **fluid time**: count ticks (`Fluid::GetStats().ticks`) or wait on a state (`Fluid::Asleep()`), not on
  seconds (#1431, #1835: issue texts not re-read). The idiom (`tests/scenarios/fluid_pour_dry.cpp`): keep `tick0`,
  fluid seconds = `(ticks - tick0) * 0.025`; give the step about twice that in sim time and the scenario a wall
  `timeout` to match (fluid time ran at ~0.1 x sim on the headless CPU kernel, per `fluid_luna_pour.cpp`).
- Never read the wall clock in a scenario: static check 11 (`tools/ci/wall_clock_check.sh`) refuses `GetTime()` and
  the like (docs/notes/testing.md).
- Before filing a game bug, read `scenario_history(name)`.
- Known today: `fluid/flow` "the water went to sleep" fails ~75% on the runner (#2631 (fluid/flow sleep check on the
  runner)); `fluid/flow-meter` and `fluid/pond` are local-only (#1447).
- `fluid/flow-meter`'s paired steady-brick checks (#674) run in GPU mode only (CPU mode gets a note instead) and wait on `publishBrick`'s settle-window verdict: `winFlow`, the ticks in the `kSettleSteps` window where the GPU readback flagged the brick as changed, against `winTicks`, plus net flow past `kSteadyNet` and volume held. A loaded runner can lag that count, so the checks can be red without a water regression - and neither `fluid/flow-meter` nor `fluid/pond` is a line in `known_failures.txt`: a red run is not already known.
