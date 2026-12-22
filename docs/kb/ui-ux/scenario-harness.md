---
id: ui-ux.scenario-harness
title: The scenario harness - SCENARIO, steps, checks, verdict
kind: subsystem
area: ui-ux
topics: [scenarios, testing, harness]
sources: [src/space/scenario.h, src/space/scenario.cpp:Scenario_PrepareArgs, "docs/notes/testing.md", "#870", "#2137", "#2436", "#2130", src/space/scenario.cpp:WallFactor, "#1054"]
paths: [src/space/scenario.h, src/space/scenario.cpp, tests/scenarios]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-factcheck-water-3893
status: reviewed
---
A scenario is a named test that runs inside the real game. Files live in `tests/scenarios/*.cpp`; each `SCENARIO("area/name") { ... }` block (`src/space/scenario.h`) fills a `ScenarioDef s`.

**ScenarioDef (defaults):** `tags`, `world = Sandbox` (or `Planet`), `seed = 42`, `timeout = 180.0` (seconds of sim time, not counting world work), `args`, `env`, `record = true`, `needsPlanetField = true`, `needsWorld = true`, `expectNoClip`, `realTime`, `needsRender`, `lod = 0.0`, `loading`; steps via `s.step(name, deadline, fn)` (the step is done when `fn(ScenarioCtx&)` returns true). `env` overwrites values set outside.

**ScenarioCtx:** `world`, `body` (`world.objects[0]`), `field`, `t` / `T` (sim seconds in the step / scenario), `clock` (what deadlines count), `wall`, `frame`, `stepIndex`. Checks and helpers: `check`, `eq`, `near`, `lt`, `gt`, `between`, `timingLt`, `metric`, `note`, `fail`, `waitingFor`, `waitingForWall`, `shot` (320x180 compare with a baseline), `hashState` (`"factory"`, `"edits"`, `"water"` against `tests/scenarios/golden_hashes.txt`), `camera`, `spawnDirLocal`, `cue`, `grab`.

**Check vs fail:** `c.check` records and returns the verdict without stopping the step; the scenario still ends FAIL. `c.fail(reason)` ends it at once.

**Run:** `game.exe --scenario NAME`. `Scenario_PrepareArgs` rewrites the command line (`ui-ux.switch-scenario-env-and-flags`). Results: `<out>/<name>/results.json`. Exit code 0 for PASS or SKIP, else 1.

**Loading timeouts (`main.cpp`, wall clock):** 120 s in a scenario (GUESS); outside, 20 s or 90 s preparing a spawn, scaled up under a low CPU-thread cap. `RAYLIBGAME_LOAD_TIMEOUT_S` overrides all. A timeout is noted and counted (`Scenario_LoadTimedOut`); only a `perf/` or `soak/` scenario's PASS becomes FAIL.

**Watchdog and wall backstop:** a thread in `scenario.cpp` ends the run with TIMEOUT (`_Exit(3)`) when the main loop stops for max(120 s, `timeout` x `WallFactor()`). `WallFactor()` is `RAYLIBGAME_SCENARIO_WALL_X` (min 1), default 4. A run also ends TIMEOUT when wall time since the world was ready passes `timeout` x `WallFactor()`; the reason then gives the sim seconds reached. `RunMany` kills a child after that product plus 240 s.

**A mid-run death leaves RUNNING:** the child writes verdict RUNNING at start. `RunMany` synthesizes TIMEOUT or ERROR only when results.json is missing or empty.

**No-render:** with `RAYLIBGAME_SCENARIO_NO_RENDER=1` and no recording, a scenario without pictures draws nothing and `c.shot` fails. `needsRender`, `legacyDrives`, tag `visual` and `visual/`, `light/`, `perf/` names still draw.

**Where they run:** the runner and the sandbox. Each scenario is in exactly one of the workflow's four tag lists unless it has a local-only tag (static check 5). Lists in `tools/ci/`: `scenario_owners.txt`, `scenario_map.txt`, `known_failures.txt`, `nightly_scenarios.txt`. See `ui-ux.recipe-write-a-scenario`.
