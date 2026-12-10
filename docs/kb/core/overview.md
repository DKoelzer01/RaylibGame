---
id: core.overview
title: Core: the rules that hold in every area, and where the code lives
kind: overview
area: core
topics: [layout, threads, build, tests, saves, doubles]
sources: [CMakeLists.txt, src/engine/dvec3.h:DVec3, src/engine/worldtypes.h:Planetoid, src/engine/scene.h:Scene, src/engine/jobsystem.h:JobSystem, src/engine/simclock.h, src/engine/saveversion.h:kSaveVersion, src/space/scenario.h, tools/ci/static_checks.sh, "CLAUDE.md"]
paths: [CMakeLists.txt, src/engine/worldtypes.h, src/engine/jobsystem.h, src/engine/simclock.h, src/engine/saveversion.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
RaylibGame is a C++17 game on raylib 5.5 with an OpenGL 4.3 core context: a planet-scale voxel survival game.

**Code layout** (CMakeLists.txt)
- `src/engine/*.cpp` -> static library `engine` (terrain, world, plots and parts, factory, fluids, saves, net transport,
  audio, rendering). It never includes game code (`core.engine-boundary`).
- `src/space/*.cpp` -> object library `game_objs`; with `src/space/main.cpp` and every `tests/scenarios/*.cpp` it links
  into `game` (game.exe).
- `game_tests`: GoogleTest exe built from every .cpp that has an `#ifdef RAYLIBGAME_UNIT_TESTS` block (`core.recipe-unit-tests`).
- `resources/data/*.txt`: content tables read at run time (`core.data-files`); `resources/compute/*.comp` and the other
  shaders; `tests/saves/v13`, `v14`: golden saves.
- `src/space/main.cpp` is one very large file: the argv parsing, the frame loop and the legacy `--test-*` benches.

**Rules every change must respect** (one card each)
- Positions: authoritative positions are doubles (`DVec3`); floats are only camera-relative render space
  (`core.planet-scale-doubles`, `core.body-transforms`, `core.render-origin-drawing-only`, `core.position-spaces`).
- Identity: things are named across the network and in frames by NetId, never by pointer (`core.netid-not-pointers`).
- Threads: raylib and GL only on the main thread; workers make CPU data (`core.gl-main-thread`, `core.job-system`).
- GL: 4.3 is the floor; anything newer is optional behind `GL_Caps()`; GPU paths keep a CPU path (`core.gl-43-floor`,
  `core.null-gl-cpu-paths`).
- Time: gameplay runs in fixed 60 Hz steps and reads `SimTime()`, never the wall clock (`core.sim-clock`).
- Determinism: no FMA contraction, integer-only factory sim files, the CPU terrain bit-exact with its GLSL twin
  (`core.fp-determinism`, `core.integer-sim-files`, `core.cpu-gpu-terrain-twin`).
- Order and numbers: part types, `kNetProtocol`, `kSaveVersion`, `kErosionBakeVersion` (`core.part-type-order`,
  `core.versioned-numbers`, `core.saves-versioning`); a removed part stays in its plot as `PartType::Count`
  (`core.gotcha-removed-part-is-count`); line order in some data tables is identity
  (`core.gotcha-positional-data-tables`).

**Entry points**
- `main()` in src/space/main.cpp: `Scenario_PrepareArgs` first, then logging, argv flags, the window, the world, the loop.
- The world: `Scene` (scene.h) holds `objects`; bodies are `Planetoid` (worldtypes.h); built things are parts in plots
  (plots.h).
- Tests: `--scenario NAME` (`core.recipe-scenario`), legacy `--bench N --test-*` flags (`core.bench-flags`), unit tests.

**Threads** (`core.threads`): `main` (all raylib and GL, the gameplay steps); `jobN` workers of `JobSystem` (chunk
builds, the CPU fluid step); `factory` and its `factory-w` workers; the audio mixing thread and Steam Audio's
simulation thread; `log`. World generation runs its own thread teams behind the loading screen (`gWorldGenWait`).

**Build and test** start at `core.recipe-build`; where each kind of test runs: `core.test-map-where-tests-run`.

Process rules (issues, PRs, the machine slot, code_worker) are in CLAUDE.md and the tools-and-ci and infrastructure
areas, not here.
