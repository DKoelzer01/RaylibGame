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

**ScenarioDef (defaults):** `tags`, `world = ScenarioWorld::Sandbox` (or `Planet`), `seed = 42`, `timeout = 180.0` (sim seconds, held time excluded; wall backstop `timeout` x `WallFactor()`), `args`, `env` (overwrites values set outside), `record = true`, `needsPlanetField = true`, `needsWorld = true`, `needsGpuFluid = false`, `expectNoClip`, `realTime`, `needsRender`, `lod = 0.0`, `loading` (a function run on the loading screen); steps via `s.step(name, deadline, fn)` (default deadline 60.0 sim seconds; the step is done when `fn(ScenarioCtx&)` returns true). `legacyFlag`, `legacyDrives`, `shots` and `shotTolerance = 3.0` belong to old flag-driven benches wrapped as scenarios: do not use them in new ones.

**ScenarioCtx:** `world`, `body` (`world.objects[0]`), `field`, `t` / `T` (sim seconds in the step / scenario), `clock` (what deadlines count), `wall`, `frame`, `stepIndex`. Checks and helpers: `check`, `eq`, `near`, `lt`, `gt`, `between`, `timingLt`, `metric`, `note`, `fail`, `waitingFor`, `waitingForWall`, `shot` (320x180 compare with a baseline), `hashState` (`"factory"`, `"edits"`, `"water"` against `tests/scenarios/golden_hashes.txt`), `camera`, `spawnDirLocal`, `cue`, `grab`.

**Check vs fail:** `c.check` records and returns the verdict without stopping the step; the scenario still ends FAIL. `c.fail(reason)` ends it at once.

**Run:** `game.exe --scenario NAME`. `Scenario_PrepareArgs` rewrites the command line (`--bench 0.1`, fixed dt, the scenario's seed (default 42), 960x540 window, lockstep fluids, a recording unless `--scenario-no-record` or `s.record = false`; details in `ui-ux.switch-scenario-env-and-flags`). Results: `<out>/<name>/results.json`. Exit code 0 for PASS or SKIP, else 1 (`Scenario_Shutdown`, #2137).

**Loading timeouts (#2436, #2586; `main.cpp`, wall clock):** 120 s in a scenario (GUESS); outside, 20 s or 90 s preparing a spawn, scaled up under a low CPU-thread cap. `RAYLIBGAME_LOAD_TIMEOUT_S` overrides all. A timeout is noted and counted (`Scenario_LoadTimedOut`); only a `perf/` or `soak/` scenario's PASS becomes FAIL.

**Watchdog and wall backstops (#1422, #1054):** a thread in `scenario.cpp` ends the run with TIMEOUT (`_Exit(3)`) when the main loop stops (no frame) for max(120 s, `timeout` x `WallFactor()`). It is the only harness thread; `c.note` takes its mutex. `WallFactor()` is the fixed `RAYLIBGAME_SCENARIO_WALL_X` env (min 1), default 4 - never measured. The same factor is the in-run wall backstop: a run whose wall time since the world was ready passes `timeout` x `WallFactor()` ends TIMEOUT (the reason says "the run stopped advancing" and gives the sim seconds reached when the sim time is still under `timeout`), and `RunMany` kills a child after that product plus 240 s. Under CPU starvation the sim clock stalls: a box slower than the wall backstop turns long scenarios into TIMEOUT, so a TIMEOUT alone is not a regression - read the sim-vs-wall seconds in the reason.

**A step body is never preempted by a step deadline:** the deadline and the in-run wall backstop are checked between frames, so a step doing heavy synchronous work runs to its end; only the watchdog (no frame for the limit above) or `RunMany`'s parent kill limit ends it. Split heavy work into several steps.

**A mid-run death leaves results.json at RUNNING:** the child writes verdict RUNNING at start. `RunMany` synthesizes TIMEOUT or ERROR only when the file is missing or empty - a RUNNING file left by a killed child is never overwritten, so "N still RUNNING" counts every mid-run death (killed, OOM, crashed) and the real verdict is lost.

**No-render (#2130):** with `RAYLIBGAME_SCENARIO_NO_RENDER=1` and no recording, a scenario without pictures draws nothing and `c.shot` fails. `needsRender`, `legacyDrives`, tag `visual` and `visual/`, `light/`, `perf/` names still draw. The runner uses no-render for its headless parts.

**Globals:** `gScenarioInput` (the game takes gameplay input during a bench run while set), `gScenarioCamera`.

**Where they run:** the runner (by tag) and the sandbox; rendering and feel as GPU jobs. Each scenario is in exactly one of the workflow's four tag lists unless it has a local-only tag (static check 5). Lists in `tools/ci/`: `scenario_owners.txt`, `scenario_map.txt` (changed files to scenarios), `known_failures.txt`, `nightly_scenarios.txt`. See `ui-ux.recipe-write-a-scenario`, `ui-ux.gotcha-sim-deadline-vs-wall-work`, `water.test-map-where-tests-run`.

Unit tests of the harness: `ScenarioVerdict.FailedChecksAreNamed`, `Scenario.ReplaceFileOverwrites`; scenarios `harness/exit-code`, `harness/load-timeout`, `harness/held-deadline` (`ui-ux.test-map-harness-audio`).

**Draw counters read the previous frame.** `Scenario_Frame` (`src/space/scenario.cpp`, called from `src/space/main.cpp`) runs at the top of a main-loop iteration, before that frame's sim steps and before `drawScene`, so counters set during drawing — `LocalLights_Count()`, `Projectiles_TrailsDrawn()` — report the previous drawn frame. A step that fires a bolt and samples in the same call sees the frame before the bolt existed; they also stay 0 when `drawScene` returns early (no render, headless). There is no draw-every-Nth-frame switch: drawing is all-or-nothing via the harness switch `RAYLIBGAME_SCENARIO_NO_RENDER=1` (`src/space/scenario.cpp`), which sets `RAYLIBGAME_NO_RENDER` and applies only to scenarios that take no picture and keep no recording; separately, a picture selection filter, `RAYLIBGAME_SCENARIO_PICTURES=skip|only`, is decided by `NeedsPictures` (`src/space/scenario.cpp`). `c.shot`'s `LoadImageFromScreen` (`src/space/scenario.cpp`) likewise reads the previous frame's draw, so a capture/check scheme must force a draw on the frame before it.
