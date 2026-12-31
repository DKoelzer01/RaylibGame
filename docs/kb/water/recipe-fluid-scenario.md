---
id: water.recipe-fluid-scenario
title: How to write a fluid scenario that also passes on the runner
kind: recipe
area: water
topics: [tests, scenarios, fluids, recipe]
sources: [tests/scenarios/fluid_lava_spread.cpp, tests/scenarios/fluid_pour_dry.cpp, tests/scenarios/fluid_mass_ledger.cpp, src/space/scenario.h:ScenarioDef, src/space/scenario.h:ScenarioCtx, "docs/notes/testing.md", "#1431", "#1447"]
paths: [tests/scenarios, src/space/scenario.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 fa7f157d water-session
status: reviewed
---
Model to copy: `tests/scenarios/fluid_lava_spread.cpp` (about 50 lines). A new file needs `cmake build/check` re-run.

1. **Shape.** `SCENARIO("fluid/<name>") { ... }` fills a `ScenarioDef& s`: `s.tags = { "fluid" }` (the runner selects
   by tag), `s.world = ScenarioWorld::Sandbox`, `s.args = { "--day" }`, `s.timeout` (wall seconds for the whole
   scenario, default 180), `s.env` for switches. Steps: `s.step("name", <sim s allowed>, [](ScenarioCtx& c) { ...;
   return done; })`.
2. **Prefer the sandbox.** Flat ground, no generated water, runs on the hosted null-GL shards (CPU kernel) and the
   runner. A planet scenario runs on the runner only and must find its spot: print what the spot is
   (`water.gotcha-check-the-spot`).
3. **Settle first:** a step that waits for `c.T >= 2.0 && WorldIdle()`. Before pouring, also wait for `Fluid::Asleep()`: `WorldIdle()` ignores the fluid pending queue, so bricks from a fresh dig can still be unclassified; unready bricks hold no flow and a pour drops its leftover there (`Fluid::PourDropped()`). `fluid/u-bend` failed this way.
4. **Act through the API:** `Fluid::Pour(*c.body, localPos, m3, kind)`, `Fluid::Take`, terrain edits. Positions are
   body-local. Look a kind up with `Fluid::KindByName` and fail clearly if it is -1.
5. **Wait in fluid time or on a state.** `c.t` is sim seconds in the step; for long waits count
   `Fluid::GetStats().ticks` (x 0.025 s) or wait for `Fluid::Asleep()` (`water.gotcha-fluid-time-on-runner`). Say
   what you wait for with `c.waitingFor(...)`. Never the wall clock.
6. **Read the simulation's own numbers** for volume: `Fluid::VolumeIn` (a box in the site), `GetStats().volume`,
   `GetLedger()`. `WaterAt` / `FluidAt` are the published, gameplay view. For volume accounting set
   `RAYLIBGAME_FLUID_NOEVAP=1` in `s.env`, or drying eats the films.
7. **Assert with margins:** `c.near(what, value, want, tol)`, `c.gt`, `c.lt`; `c.metric` and `c.note` for readouts.
   Put the measured values in a comment beside the limits (seed, env switches).
8. **Show it:** `c.camera(eye, target, up)` on what is tested, outside the terrain.
9. **Twins:** the `-cpu` variants are named variants of the same CPU scenario (`FLUID_CPU` is gone with the GPU
   sim, #4907); add one only when the variant differs in build arguments, not in env.
10. **Timing checks** (`timingLt`) are judged on this PC only; the runner sets `RAYLIBGAME_TIMING_GATES=0`.

Do not: turn lockstep off unless the test is about play-mode behaviour (then tag it `local`: it cannot run on the
runner (parity scenarios are gone, #4907); assert an exact volume with lava beside water
(`fluid/lava-water` asserts loose bounds); add a `--test-*` flag (new tests are scenarios).
