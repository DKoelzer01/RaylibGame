---
id: core.gotcha-working-directory
title: The game and game_tests load assets relative to the working directory
kind: gotcha
area: core
topics: [build, run, assets, paths]
sources: [CMakeLists.txt, tools/regression.sh, "docs/notes/testing.md Unit tests", "CLAUDE.md Build and run"]
paths: [CMakeLists.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
Symptom: the game starts with missing shaders, textures or data; or unit tests that read `resources/` fail only when
started from another folder.

Cause: assets load by relative path (`resources/...`, `assets/...`). CMakeLists.txt says of the exe: "Assets load
relative to the working directory: put the exe at the repo root"; `GAME_OUTPUT_DIR` defaults to the repo root for that
reason.

Data tables load the same way, once per process, on first use: `Conduit_Materials` (src/engine/conduit.cpp) is a
function-local static that reads `resources/data/conduits.txt` by a working-directory-relative path, and
`UnitTest::EnsureItemDB` (tests/unit/unit_helpers.cpp) reads `resources/data/items.txt` the same way. Started from
another folder the conduit catalog comes back empty: its parse errors only log a warning, so every material lookup
fails (the tube-material test in the conduit.cpp unit-test block depends on the repo root as the working directory).

What to do:
- Run `build/check/bin/game.exe` and `build/check/bin/game_tests.exe` with the **checkout root as the working
  directory** (the path to the exe is given, the cwd stays the root).
- A run folder elsewhere needs `resources/` and `assets/` in it (copies or junctions; `tools/regression.sh` `RUNDIR`,
  `SNAPSHOT=1`).
- An agent build dir must set `-DGAME_OUTPUT_DIR=<dir>/bin`; the default would overwrite the user's root `game.exe`
  (`core.never-overwrite-root-exe`).
- `log.txt` and `saves/` are also written relative to the cwd (`Log_Open("log.txt")` in main.cpp).
