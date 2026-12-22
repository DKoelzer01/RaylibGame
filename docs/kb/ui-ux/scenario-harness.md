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
verified: 2026-12-13 2b63374d kb-uiux-open-cards-3893c
status: reviewed
---
A scenario is a named test that runs inside the real game. Files live in `tests/scenarios/<area>_<name>.cpp`; each has one or more `SCENARIO("area/name") { ... }` blocks (macro in `src/space/scenario.h`) that fill a `ScenarioDef s`.

**ScenarioDef fields (defaults):** `tags`, `world = ScenarioWorld::Sandbox` (or `Planet`), `seed = 42`, `timeout = 180.0` (sim seconds, held time excluded; wall backstop `timeout` x `WallFactor()`), `args`, `env`, `record = true`, `needsPlanetField = true`, `needsWorld = true`, `needsGpuFluid = false`, `expectNoClip`, `realTime`, `needsRender`, `lod = 0.0`, `loading` (a function run on the loading screen), and steps added with `s.step("name", deadlineSeconds, [](ScenarioCtx& c) { ...; return done; })` (default deadline 60.0 sim seconds). `legacyFlag`, `legacyDrives`, `shots` and `shotTolerance = 3.0` belong to old flag-driven benches wrapped as scenarios: do not use them in new ones.

**ScenarioCtx:** `c.world`, `c.body` (`world.objects[0]`), `c.field`, `c.t` (sim seconds in this step), `c.T` (since the scenario began), `c.frame`, `c.stepIndex`, `c.clock` (what the step deadline counts: sim time outside streaming and waits), `c.wall` (needs a `wall-clock:` comment). Checks: `c.check(name, ok, detail)`, `c.eq(name, v, want, tol)`, `c.near`, `c.lt`, `c.gt`, `c.between`, `c.timingLt`, `c.metric`, `c.note`, `c.fail`, `c.waitingFor`, `c.waitingForWall`, `c.shot(name, tolerancePct)` (320x180 compare against a baseline on the share), `c.hashState(label, subsystems)` (golden hashes in `tests/scenarios/golden_hashes.txt`), subsystems `"factory"`, `"edits"`, `"water"`; `c.camera(eye, target, up)` in body-local coordinates, `c.spawnDirLocal()`, `c.cue`, `c.grab`.

**Check vs fail:** `c.check(name, ok, detail)` records the verdict and returns it - it does not stop the step; a step returning true after a failed check lets later steps run (the scenario still ends FAIL and names the failed check). `c.fail(reason)` ends the scenario now with FAIL (src/space/scenario.h): use it, not a bare `return`, when a step must not continue.

**Run:** `game.exe --scenario NAME`. `Scenario_PrepareArgs` rewrites the command line (`--bench 0.1`, fixed dt, the scenario's seed (default 42), 960x540 window, lockstep fluids, a recording unless `--scenario-no-record` or `s.record = false`; details in `ui-ux.switch-scenario-env-and-flags`). Results go to `<out>/<name>/results.json`. The process exit code is 0 for PASS or SKIP and 1 otherwise (`Scenario_Shutdown`, #2137).

**Hooks called by main.cpp:** `Scenario_PrepareArgs`, `Scenario_Setup`, `Scenario_Frame`, `Scenario_Loading`, `Scenario_Shutdown`, `Scenario_Active`.

**Loading timeouts (#2436, #2586; `main.cpp`, wall clock):** a loading screen in a scenario may take 120 s (GUESS); outside scenarios 20 s, or 90 s while preparing a spawn (both scaled up on a low CPU-thread cap). `RAYLIBGAME_LOAD_TIMEOUT_S` overrides all three. A timeout is recorded by `Scenario_LoadTimedOut`; it turns a PASS into FAIL only for `perf/` and `soak/` scenarios.

**Watchdog and wall backstops (#1422, #1054):** a thread in `scenario.cpp` ends the run with TIMEOUT (`_Exit(3)`) when no frame arrives for max(120 s, `timeout` x `WallFactor()`, default 4). It is the only harness thread; `c.note` takes its mutex. `WallFactor()` is the fixed `RAYLIBGAME_SCENARIO_WALL_X` env (min 1) or the built-in default - never measured. The same factor is the in-run wall backstop: a run whose wall time since the first step passes `timeout` x `WallFactor()` ends TIMEOUT ("the run stopped advancing" when the sim time is still under `timeout`), and `RunMany`'s parent kill limit is `timeout` x `WallFactor()` plus a fixed allowance. Under CPU starvation the sim clock stalls: a box slower than the wall backstop turns long scenarios into TIMEOUT, so a TIMEOUT alone is not a regression - read the sim-vs-wall seconds in the reason.

**A step body is never preempted by a step deadline:** the deadline and the in-run wall backstop are checked between frames, so a step doing heavy synchronous work runs to its end; only the watchdog (no frame for the limit above) or `RunMany`'s parent kill limit ends it. Split heavy work into several steps.

**A mid-run death leaves results.json at RUNNING:** the child writes verdict RUNNING at start (a crash leaves the file behind). `RunMany` synthesizes TIMEOUT or ERROR only when the file is missing or empty - a RUNNING file left by a killed child is never overwritten, so "N still RUNNING" counts every mid-run death (killed, OOM, crashed) and the real verdict is lost.

**No-render (#2130):** with `RAYLIBGAME_SCENARIO_NO_RENDER=1` and no recording the game draws nothing; `c.shot` fails there, so set `s.needsRender = true` for a scenario that needs pictures (`visual/`, `light/`, `perf/` count as set). The runner uses no-render for its headless parts.

**Globals:** `gScenarioInput` (the game takes gameplay input during a bench run while set), `gScenarioCamera`.

**Where they run:** the runner (by tag; local-only tags stay off it) and the sandbox; rendering and feel as GPU jobs. Lists in `tools/ci/`: owners, map from changed files to scenarios, known failures, nightly-only. See `ui-ux.recipe-write-a-scenario`, `ui-ux.gotcha-sim-deadline-vs-wall-work`, `water.test-map-where-tests-run`.

Unit tests of the harness: `ScenarioVerdict.FailedChecksAreNamed`, `Scenario.ReplaceFileOverwrites`; scenarios `harness/exit-code`, `harness/load-timeout`, `harness/held-deadline` (`ui-ux.test-map-harness-audio`).
