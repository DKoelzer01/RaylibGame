---
id: water.test-map-fluid-planet-scenarios
title: What the planet fluid scenarios check (flow, spring, slope, pond)
kind: test-map
area: water
topics: [tests, scenarios, fluids, rivers, ponds, springs]
sources: [tests/scenarios/fluid_flow.cpp, tests/scenarios/fluid_flow_meter.cpp, tests/scenarios/fluid_spring.cpp, tests/scenarios/fluid_slope_drain.cpp, tests/scenarios/fluid_pond.cpp, tools/ci/nightly_scenarios.txt, tools/ci/known_failures.txt, tools/ci/scenario_map.txt]
paths: [tests/scenarios/fluid_flow.cpp, tests/scenarios/fluid_flow_meter.cpp, tests/scenarios/fluid_spring.cpp, tests/scenarios/fluid_slope_drain.cpp, tests/scenarios/fluid_pond.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 fa7f157d water-session
status: reviewed
---
All run on the planet, so never on the null-GL shards.

- `fluid/flow` (tags `fluid`, `water`, `planet`): a channel cut from the nearest inland water to a
  6 m shaft and a 2 m chamber. Asserts water reached the channel's end, reached the chamber, and went to sleep.
  Timing (`timingLt`, this PC only): worst 1 s rolling mean of the fluid step < 30 ms.
  Nightly list; `scenario_map.txt` names it for `src/engine` fluid changes. Known failure: the sleep check
  (#2631).
- `fluid/flow-meter` (tags `water`, `planet`, `local`; `RAYLIBGAME_FLUID_LOCKSTEP=0`): a 1 m^3/s `Fluid::AddSource`
  at the head of a 20 m trench. After 60 s of fluid time `Fluid::FlowAt` along the trench is 0.6-1.4 m^3/s; in GPU
  mode a steady brick is found between 30 and 55 s and wakes after a 3 m^3 pour.
- `fluid/spring` (tags `fluid`, `water`, `planet`): the nearest spring within 10 km, 30 s at `Fluid::SetSpeed(6)`.
  Asserts a source, total volume > max(0.5, 2 x cell size) m^3, share within 3 m of the spring < 0.6.
  Quarantined: full tier.
- `fluid/slope-drain` (tags `fluid`, `water`): a slope of grade 0.15-0.7 within 80 m; 0.5 m^3 poured
  at its top. At 240 s: poured > 0.4 m^3, 0 cells of fill 3-9, fewer than 3 cells of fill 1-2, < 1 litre on the
  upper 6 m. Quarantined: full tier.
- `fluid/pond` (tags `water`, `planet`, `saves`, `slow`, `local`; `RAYLIBGAME_FLUID_LOCKSTEP=0`):
  drains the nearest pond into a pit. Asserts the pond simulated (`basinBricks > 0`), its top drained, the
  pit wet, the drained shore read as dry, 0 trees in the bed; after save, a 300 m move
  and load: still simulated, drained, pit full; a 3 s swim: in water in 90% of frames, sink rate < 1 m/s.

`flow-meter` and `pond` cannot be parity scenarios: `--scenario-parity` needs lockstep.
