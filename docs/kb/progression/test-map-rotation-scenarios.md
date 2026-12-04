---
id: progression.test-map-rotation-scenarios
title: Scenarios for rotation: cranks, shafts, wheels and rotation machines
kind: test-map
area: progression
topics: [tests, scenarios, rotation]
sources: [tests/scenarios/factory_rotation.cpp, tests/scenarios/factory_rotation_age.cpp, tests/scenarios/factory_rotation_sources.cpp, tests/scenarios/factory_rotary_sieve.cpp, tests/scenarios/factory_rotary_pump.cpp, tools/ci/known_failures.txt, tools/ci/nightly_scenarios.txt]
paths: [tests/scenarios/factory_rotation.cpp, tests/scenarios/factory_rotation_age.cpp, tests/scenarios/factory_rotation_sources.cpp, tests/scenarios/factory_rotary_sieve.cpp, tests/scenarios/factory_rotary_pump.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 fa7f157d progression-verify
status: draft
---
Five sandbox scenarios; parts are placed with `BuildTool_Place` and `RotationPlot_PartAt`, cranks turned with
`Factory::Crank`. Numbers are from the file headers; the status checks from the check lines.

| scenario | asserts |
|---|---|
| `factory/rotation` | a hand crank (256 SU at 32 RPM) on gearboxes and millstones (128 SU each): 2 millstones = 100% stress, full speed; 4 = 200%, 16 RPM, status Working and "Slowed"; 5 = 250%, 12.8 RPM, "Too slow" and `NoPower`; crank let go: the gauge says "Stopped". Two small cogs turn opposite ways at the same speed, a large cog at half speed. 27 checks |
| `factory/rotation-age` | a trip hammer works an iron bloom into an ingot and a mixer stirs copper and tin dust 3:1 into bronze dust, each Working on one crank |
| `factory/rotation-sources` | a water wheel in a trench fed by a 1 m^3/s spring turns with the simulated water (`Fluid::FlowAt`); a windmill under `RotationSources_SetWindOverride` runs at full speed, part speed in light wind, stands in a calm (thresholds not read) |
| `factory/rotary-sieve` | 13 gravel give 13 sand and exactly 1 iron ore (13 x 8% carried per machine) |
| `factory/rotary-pump` | at 32 RPM the pump lifts 0.5 m^3 every 25 s (20 L/s): the boiler has its first 500 L after about 25 s, the pond loses what the boiler gained; uncranked it stops |

**Runner state.** `factory/rotation` is a known failure (`tools/ci/known_failures.txt`, 1-3 of 27 checks in about 15%
of runs). `factory/rotation-sources` runs only in the full tier (`tools/ci/nightly_scenarios.txt`, 104 s).

**Do not** call `Factory::WaitTicks` every frame to read a view: `factory_rotary_pump.cpp:Watch` notes it ran the pump
about 6x faster than sim time. `factory/rotation-sources` touches Water's fluid sim: see `progression.contract-water`.
