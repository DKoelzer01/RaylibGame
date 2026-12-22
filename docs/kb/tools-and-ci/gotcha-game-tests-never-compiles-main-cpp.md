---
id: tools-and-ci.gotcha-game-tests-never-compiles-main-cpp
title: "game_tests never compiles main.cpp; a main.cpp-only change needs a $GAME test_cmd"
kind: gotcha
area: tools-and-ci
topics: [code_worker, cmake, unit-tests, test-cmd]
sources: [CMakeLists.txt, src/space/main.cpp, tools/llm-bench/worker.sh, tools/llm-bench/bin/testcmd.sh, "#1454", "#3893"]
paths: [CMakeLists.txt, src/space/main.cpp, tools/llm-bench/worker.sh, tools/llm-bench/bin/testcmd.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-15 ceaec799 kb-ci-gotchas-3893-s
status: draft
---

The unit test binary never compiles src/space/main.cpp: CMakeLists.txt's add_game function excludes it from the game's object library, and game_tests is built only from the source files that carry a RAYLIBGAME_UNIT_TESTS block (the TEST(Suite, Name) cases inside), linking the game's objects as a static library - main.cpp is not among them. A test_cmd mentioning $TESTS is therefore a KIND unit job (tools/llm-bench/worker.sh): a chunk that edits only main.cpp compiles nothing there and its change is invisible to the test. Give such a chunk a test_cmd mentioning $GAME instead (KIND game, a full build of the exe): main.cpp's argument dispatch runs the windowless self-tests --test-netproto, --test-claims and --test-net-guard, each exiting 0 on success and 1 on failure. Unit jobs re-run the cmake configure, so a file's first RAYLIBGAME_UNIT_TESTS block is picked up automatically.
