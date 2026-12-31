---
id: core.recipe-unit-tests
title: "Recipe: write and run a unit test (game_tests)"
kind: recipe
area: core
topics: [tests, unit-tests, googletest]
sources: [CMakeLists.txt, tests/unit/unit_helpers.h, "docs/notes/testing.md Unit tests (Tier 1, #869)", "#869", "#2866"]
paths: [CMakeLists.txt, tests/unit/unit_helpers.h, tests/unit/unit_helpers.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 879ace52 kb-new-cards-core-build
status: draft
---
Unit tests live at the **end of the .cpp they test**, inside a block the game never compiles:
`#ifdef RAYLIBGAME_UNIT_TESTS` / `#include "unit_helpers.h"` / `TEST(Suite, WhatItChecks) { ... }` / `#endif`.

- The `#ifdef RAYLIBGAME_UNIT_TESTS` must start its line: CMake finds test files with the regex
  `^#ifdef RAYLIBGAME_UNIT_TESTS` at configure time. After adding the **first** block to a file, re-run
  `cmake build/check`.
- `game_tests` globs only `src/engine/*.cpp` and `src/space/*.cpp` (CMakeLists.txt, the `file(GLOB_RECURSE UNIT_SCAN ...)`
  line); `tests/unit/*.cpp` is not globbed, only `tests/unit/unit_helpers.cpp` is listed explicitly in
  `add_executable(game_tests ...)` (CMakeLists.txt). A test-only `.cpp` under `src/engine` or `src/space` also compiles
  into the game binary with an empty `#ifdef` block. The CMake regex matches the start of any line, not only line 1
  (precedent: `src/space/spellrun_tests.cpp`, `#ifdef` on line 3).
- The one file that cannot carry a block is `src/space/main.cpp`: the glob covers `src/space/*.cpp`, and main.cpp already defines `main`, while game_tests links `GTest::gtest_main`, which supplies its own `main` - two definitions of `main`, a link error. Host-side tests (session and remote state) go into a file that already has a file-scope block instead: `src/space/hostserver.cpp`, whose block runs to the end of the file and whose tests name the file-scope globals (`sessions`, `remotes`) unqualified.
- `game_tests` compiles each such file again with the define and links everything else from the game's own objects.
  150 files carry tests (1,039 `TEST`/`TEST_F` lines at b5be3c6c). A file with a fixture uses `TEST_F`.
- No window and no GL in a unit test. Helpers (`tests/unit/unit_helpers.h`, namespace `UnitTest`):
  `EnsureItemDB()` (the item and recipe tables, once per process); `ScratchDir()` and `ScratchFile()` (temp files; use
  `ScratchFile()` instead of `tmpfile()`, which returns NULL on the Windows dev PC, #2866); `FieldOnlyScene()` (a
  zero-filled `Scene` whose constructor never ran: only for code that reads plain fields such as `renderOrigin`).
  `FieldOnlyScene`'s zero-filled `Scene` holds no objects, so `GravityAt` (src/engine/world.cpp, `GravityAt`: it
  iterates the object list with `dynamic_cast`) returns zero gravity and no update or physics runs on a
  `FieldOnlyScene`.
- `Scene`'s own constructor loads meshes and shaders (src/engine/scene.cpp:Scene::Scene): a module whose per-frame API takes
  `Scene&` needs a Scene-free test hook for that logic (precedent `TraderPanel_TestUpdate`, src/space/traderpanel.cpp).
- Tests run from the repo root (`core.gotcha-working-directory`).
- The whole suite stays under 30 s (testing.md), and CTest gives each test a 30 s timeout (CMakeLists.txt): no sleeps,
  no big worlds.

**Run**
- Build: `tools/quiet.sh -- cmake --build build/check --target game_tests -j 4`.
- Run: `ctest --test-dir build/check -j 4`, or `build/check/bin/game_tests.exe` from the repo root
  (`--gtest_filter=Suite.*`, `--gtest_brief=1`). A local run needs the machine slot (CLAUDE.md).
- Without this PC: `tools/sandbox.sh '$TESTS --gtest_brief=1'`.
- Hosted CI runs `game_tests` on Windows and Linux for every PR: do not rerun the suite locally just to check a PR.

**For a code_worker spec:** name the file, the suite and test names, the inputs and the expected values; a test+fix
chunk sets `must_fail_on_base=true` (CLAUDE.md).

What belongs elsewhere: anything that needs a running world (terrain streaming, the player walking, machines over
time) is a scenario (`core.recipe-scenario`).
