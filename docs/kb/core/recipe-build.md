---
id: core.recipe-build
title: Recipe: build the game (agent build in build/check)
kind: recipe
area: core
topics: [build, cmake, warnings]
sources: [CMakeLists.txt, "CLAUDE.md Build and run", "docs/notes/testing.md", tools/sandbox.sh, "#1758", "#1378", "#1876"]
paths: [CMakeLists.txt, tools/quiet.sh, tools/sandbox.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
Toolchain: CMake (>= 3.24) with w64devkit's GCC (MinGW Makefiles) on Windows; C++17. No python on this PC.

1. **PATH** (Git Bash): `export PATH="/c/Program Files/CMake/bin:/c/raylib/w64devkit/bin:$PATH"`.
2. **Configure once per worktree** (the `new-worktree` skill does it): copy the gitignored `CMakeUserPresets.json` in
   and configure `build/check` with `-DGAME_OUTPUT_DIR=<worktree>/build/check/bin` and `-DRAYLIBGAME_FAST_BUILD=ON`
   (`core.never-overwrite-root-exe`, `core.switch-fast-build`). If the first configure fails reading `a.exe`
   (antivirus scan), rerun it.
3. **Build:** `tools/quiet.sh -- cmake --build build/check -j 4` -> `build/check/bin/game.exe`. Target `game_tests` for
   the unit tests. `quiet.sh` keeps the exit code and prints errors, distinct warnings and the log path
   (`build/logs/`).
4. **Re-run `cmake build/check`** after adding a new .cpp (CLAUDE.md; the globs are `CONFIGURE_DEPENDS`, but re-run
   anyway) and after adding the **first** `#ifdef RAYLIBGAME_UNIT_TESTS` block to a file (the scan for test files runs
   at configure time).
5. **Read the warnings** for files you touched. Flags: `-Wall -Wno-missing-braces -Werror=format
   -Werror=format-security -ffp-contract=off`. A printf format mismatch fails the build (#1378).
6. **Gate every run on the build's exit code** (`core.gotcha-stale-exe`).

Other builds:
- **No local build needed:** `tools/sandbox.sh` builds your last commit on deweyserver (`core.recipe-sandbox`); hosted
  CI builds every PR on Windows and Linux.
- **Multiplayer transport:** `-DENABLE_GNS=ON` after `tools/build_gns.sh`; without it `src/engine/net.*` are stubs and
  net tests SKIP.
- **Linux server:** `tools/build_linux.sh` (`RAYLIBGAME_HEADLESS=ON`, the default on Linux).
- **Timing:** needs `-DRAYLIBGAME_FAST_BUILD=OFF` (-O3) and a quiet machine slot.

Rules around it (CLAUDE.md): a PostToolUse hook rebuilds after each C++ edit and reports errors and warnings in the
edited file; builds are refused during another session's quiet window (`tools/slot.sh wait-quiet`); never build or run
while the user playtests.

In a delegated or local-model session you normally do not build at all: you write the spec, code_worker builds in the
sandbox.
