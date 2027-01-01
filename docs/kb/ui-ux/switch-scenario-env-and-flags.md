---
id: ui-ux.switch-scenario-env-and-flags
title: Scenario command line and env switches
kind: switch
area: ui-ux
topics: [scenarios, testing, env, cli]
sources: [src/space/scenario.h, src/space/scenario.cpp:Scenario_PrepareArgs, "docs/notes/testing.md", "#870", "#2130"]
paths: [src/space/scenario.h, src/space/scenario.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
**Command line:** `--scenario NAME|tag:TAG|all|a,b` (several names or a tag run each in its own process), `--scenario-list [tag:TAG]`, `--scenario-out DIR` (default `%TEMP%/raylibgame_scenarios/<time>`), `--scenario-keep`, `--scenario-no-record`, `--scenario-report IN [OUT.html]`, `--scenario-ab`, `--tier-report`.

**Env the harness reads:** `RAYLIBGAME_SCENARIO_NO_RENDER=1` (draw nothing unless recording or `needsRender`), `RAYLIBGAME_SCENARIO_WALL_X` (watchdog factor, default 4.0), `RAYLIBGAME_SCENARIO_SKIP_FILE` (names to skip, #2121). `RAYLIBGAME_SCENARIO_SEED`, `RAYLIBGAME_TIMING_GATES=0` (`timingLt` only reports; the runner sets it), `RAYLIBGAME_PROFILE=0` (profiler off; on by default in scenarios).

**Env the harness sets for every scenario:** `RAYLIBGAME_FLUID_LOCKSTEP=1`, `RAYLIBGAME_BENCH_WARMUP=0`, then the scenario's `s.env`. These are set with overwrite (`SetEnv` in scenario.cpp), so a switch a scenario forces in `s.env` cannot be turned off or A/B'd from the process env: edit the scenario or add a twin. `RAYLIBGAME_LOAD_TIMEOUT_S=<n>` (read in `main.cpp`) overrides the loading-screen timeout (120 s in a scenario).

**Args it injects:** `--bench 0.1 --seed <seed> --preload 0 --cache-verts 1 --window 960 540`, `--sandbox` for a Sandbox world, recording flags, or `--fixed-dt 0.0166666667` when not recording, `--lod <s.lod>` if set, then `s.args`.
