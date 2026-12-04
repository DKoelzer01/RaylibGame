---
id: core.recipe-unit-tests
title: Recipe: write and run a unit test (game_tests)
kind: recipe
area: core
topics: [tests, unit-tests, googletest]
sources: [CMakeLists.txt, tests/unit/unit_helpers.h, "docs/notes/testing.md Unit tests (Tier 1, #869)", "#869", "#2866"]
paths: [CMakeLists.txt, tests/unit/unit_helpers.h, tests/unit/unit_helpers.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
Unit tests live at the **end of the .cpp they test**, inside a block the game never compiles:
`#ifdef RAYLIBGAME_UNIT_TESTS` / `#include "unit_helpers.h"` / `TEST(Suite, WhatItChecks) { ... }` / `#endif`.

- The `#ifdef RAYLIBGAME_UNIT_TESTS` must start its line: CMake finds test files with the regex
  `^#ifdef RAYLIBGAME_UNIT_TESTS` at configure time. After adding the **first** block to a file, re-run
  `cmake build/check`.
- `game_tests` compiles each such file again with the define and links everything else from the game's own objects.
  150 files carry tests (1,039 `TEST`/`TEST_F` lines at b5be3c6c). A file with a fixture uses `TEST_F`.
- No window and no GL in a unit test. Helpers (`tests/unit/unit_helpers.h`, namespace `UnitTest`):
  `EnsureItemDB()` (the item and recipe tables, once per process); `ScratchDir()` and `ScratchFile()` (temp files; use
  `ScratchFile()` instead of `tmpfile()`, which returns NULL on the Windows dev PC, #2866); `FieldOnlyScene()` (a
  zero-filled `Scene` whose constructor never ran: only for code that reads plain fields such as `renderOrigin`).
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
