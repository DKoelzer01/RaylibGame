---
id: core.bench-flags
title: Legacy bench and test flags of game.exe (--bench, --test-*, --sandbox, --seed)
kind: subsystem
area: core
topics: [tests, benches, flags, main]
sources: [src/space/main.cpp, src/space/scenario.cpp:Scenario_PrepareArgs, src/engine/world.h:gSandboxWorld, tools/regression.sh, "docs/notes/testing.md", "#662", "#556", "#4089"]
paths: [src/space/main.cpp, tools/regression.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
Before scenarios, tests were flags parsed in `main()` (src/space/main.cpp). They still exist (about 160 `"--test-..."`
string literals in main.cpp) and `tools/regression.sh` runs them; **do not add new ones** (`core.recipe-scenario`).

**The usual line:** `game.exe --seed 42 --bench N --test-<name>`.

Flags verified in main.cpp:
- `--bench N`: a scripted run of N seconds (10 when no number follows), then exit; prints `bench:` lines, per-pass GPU
  and CPU timings at the end, and "bench: slow frame" for frames over 20 ms (at most 60 lines;
  `RAYLIBGAME_SLOW_REPORT_LIMIT=N` raises or lowers the cap). A `--test-*` flag holds the bench start while it runs. `--bench`, `--test-*`, `--shot-*`, `--host`, `--server`, `--join` make stdout unbuffered (#556).
- `--seed N`: the world seed. Tests use 42 (seed 42 starts at night: `--day` gives a mid-morning sun).
- `--sandbox`: a flat test plane (`gSandboxWorld`): no bake, rivers, sea, caves, rocks or trees; ready in under 1 s
  (#662). Sim benches use it.
- `--load`: load the save at start. `--bodies FILE`: the system definition. `--play-new S`.
- `--headless`: simulate, draw nothing. `--host SAVE [--port N]`, `--join ADDR`, `--server [CFG]`: multiplayer.
- `--no-msaa`, `--native-window`, `--ui`, `--log-level LEVEL`.
- `--test-terrain-gpu`, `--cave-stats R [D]`: terrain checks; cave tools need `--bench 1` to create the world
  (CLAUDE.md).
- `--record DIR` and friends are parsed by `Recorder_ParseArg`; scenario flags by `Scenario_PrepareArgs`, which runs
  first and rewrites argv.

- Also in the big loop: `--bench-fly SPEED` (streaming, e.g. `--bench 20 --bench-fly 60`), `--bench-walk`,
  `--test-planet-walk METRES`, `--test-fluid-load SIDE_M`, `--at-save` (`--load` plus the save's own camera),
  `--cam X Y Z` (a bench camera offset), `--day`, `--port N`.
- `--bench-fly` does not start the spawn preload: `BeginSpawnPreload` runs only behind `--preload-spawn` (main.cpp's
  bench branch) and inside a real new-or-loaded world's enterGame (#294). A bench-fly loading screen therefore ends on
  the play default budget with the background ring possibly still at 0% (#4089): the screen waits on foreground idle
  (`WorldIdle()` ignores ring builds, core.job-system), not on ring completion.
- Passed by the scenario harness (`Scenario_PrepareArgs`) and read in main.cpp: `--preload R` (the preload ring's
  radius in m, 0 = off, #294), `--cache-verts M` (the chunk cache in millions of vertices, #295), `--lod L` (terrain
  detail factor, #297), `--window W H` (at least 320 x 240; its own braceless loop). `--fixed-dt S` is the
  recorder's (`Recorder_ParseArg`): a fixed frame time in seconds.

**Rules**
- Erosion is the default terrain: the first planet bench on a seed bakes for about 80 s on this PC
  (testing.md; about 160 s on the runner, selfhosted.yml), cached with its save after.
- A plain planet `--bench` views from 40 m above the spawn; a camera inside terrain looks like a rendering bug
  (`core.gotcha-camera-inside-terrain`).
- Known flaky (testing.md): `--test-progression` (#372), `--test-animals` flee distance (#373).
- Leave space and asteroid tests out unless the change is about them.
- `tools/regression.sh planet` is ONE run after all fixes are in, never between fix rounds; `--only headless` runs on
  the runner, `--only local` on this PC.
- Adding a flag to main.cpp: mind the loop shapes (`core.gotcha-main-argv-loop`).
