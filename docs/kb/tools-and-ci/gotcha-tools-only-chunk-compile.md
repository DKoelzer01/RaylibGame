---
id: tools-and-ci.gotcha-tools-only-chunk-compile
title: A tools/-only chunk is never compile-verified by a unit test_cmd; prefix cmake --build
kind: gotcha
area: tools-and-ci
topics: [code_worker, ci, tooling]
sources: ["CMakeLists.txt", "tools/llm-bench/bin/testcmd.sh", "tools/llm-bench/run.sh"]
paths: ["CMakeLists.txt", "tools/llm-bench/bin/testcmd.sh"]
confidence: code-verified
verified: 2026-12-13 8d1bcd14 Tools and CI
status: draft
---
game_tests' UNIT_SCAN takes test sources only from src/engine and src/space files carrying an #ifdef RAYLIBGAME_UNIT_TESTS block (CMakeLists.txt): a file under tools/ can never carry a unit test, and a KIND unit test_cmd never compiles tools/ (with a warm build, testcmd.sh builds only game_tests). A tools/-only chunk has no compile proof from its own test_cmd.

Workaround: prefix the test_cmd with `cmake --build /cache/out/build --target <tool>` (build dir /cache/out/build, run.sh); it still counts as KIND unit (it mentions $TESTS): compile check plus engine-test regression. Put behaviour a tool needs under test in the engine library it links, and test it there (tools-and-ci.invariant-cmake-globs).
