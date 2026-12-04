---
id: core.switch-lockstep
title: Lockstep switches: what makes a scenario run repeat
kind: switch
area: core
areas: [core, progression, water]
topics: [determinism, env, scenarios, factory, fluids]
sources: [src/engine/factory.cpp:Lockstep, src/space/scenario.cpp:Scenario_PrepareArgs, src/engine/fluid.cpp, src/space/scenario.h:ScenarioCtx::hashState]
paths: [src/engine/factory.cpp, src/space/scenario.cpp, src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
Two `EnvFlag` switches (off when unset, "", "0", "false", "off"; each read once):

- `RAYLIBGAME_FLUID_LOCKSTEP`: the fluid waits for a running step instead of skipping a tick. **Every scenario gets it
  set to 1** by `Scenario_PrepareArgs` (before the scenario's own `s.env`, which may override it). Detail:
  `water.switch-fluid-lockstep`.
- `RAYLIBGAME_FACTORY_LOCKSTEP` (`Lockstep()` in factory.cpp): the factory's `Advance` waits for its thread's ticks.
  Default **off**, also in scenarios: a scenario that hashes factory state sets it in `s.env`
  (as `determinism/state-hash` does). Off, the factory thread "takes its credit whenever it gets to it, which is fine
  for play but not for a golden hash".

Scenarios also get `RAYLIBGAME_BENCH_WARMUP=0`, a fixed 1/60 s frame time and seed 42 (`core.recipe-scenario`).

Do not turn either on in play code paths; they trade frame time for repeatability.
