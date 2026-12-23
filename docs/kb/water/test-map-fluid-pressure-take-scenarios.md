---
id: water.test-map-fluid-pressure-take-scenarios
title: What the U-bend (pressure) and take scenarios check
kind: test-map
area: water
topics: [tests, scenarios, fluids, pressure, take]
sources: [tests/scenarios/fluid_u_bend.cpp, tests/scenarios/fluid_take_kind.cpp, tools/ci/nogl_exclude.txt, tools/ci/nightly_scenarios.txt, tools/ci/known_failures.txt, .github/workflows/selfhosted.yml]
paths: [tests/scenarios/fluid_u_bend.cpp, tests/scenarios/fluid_take_kind.cpp, tools/ci/nogl_exclude.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 031bbbcc coordinator-15
status: reviewed
---
Sandbox, `--day`.

**`fluid/u-bend`** (tags `fluid`, `water`, `physics-reference`): two pits 4 m deep joined by a 16 m
tunnel 1 m high. Up to 80 m^3 is poured into the near pit, 0.25 m^3 every 4th fluid tick, only
while its level is under -0.75 m. It levels until
`Fluid::Asleep()` (after 10 s) or 120 s. Asserts:
- water on the ground round the pits < 0.3 m^3;
- `Fluid::GetStats().volume` at the end within 0.5 m^3 of the volume after the pour;
- the tunnel's middle holds > 0.5 m^3;
- the two pit levels (`Fluid::SurfaceAbove`) within 0.15 m of each other;
- the legs' mean within 0.15 m of the level the poured volume fills (`Fluid::CapacityIn`).

Variants: `-off` (`RAYLIBGAME_FLUID_PRESSURE=0`), `-cpu` and `-off-cpu`. The `-cpu` ones set nothing extra: the CPU
kernel is the only one (#4907), so they repeat `fluid/u-bend` and `-off`. The two `-off` baselines fail by design
(#1168) and carry the tag `fluid-baseline` in place of `fluid`, so a `tag:fluid` run does not pick them.
Where: all four are in `nogl_exclude.txt` (no null-GL shard). `fluid/u-bend` runs on the runner by `tag:fluid`;
`-cpu` is in the nightly list (full tier).

**`fluid/take-kind`**, `-cpu` (same body; nightly list), **`fluid/take-water`** (tag `fluid`): 0.3 m^3 of
`crude_oil` or water on flat ground; from 3 s, `Fluid::Take` 0.05 m^3 within 5 m every 0.5 s until 9 s; judged
at 10 s. Asserts taken > 0.05 m^3; the published amount (`Fluid::FluidAt` / `WaterAt`, 5 m) fell by more than 0.7 x
the taken; the simulation's own (`Fluid::VolumeIn`) fell by more than 0.7 x the taken.

**`fluid/take-burst`** (tag `fluid`): 0.3 m^3 of water; at 3 s two `Fluid::Take` of 0.2 m^3 in one frame. Asserts
published > 0.2 m^3 and the two takes together < published + 0.005 m^3.

The take scenarios run on the null-GL shards and the runner.
