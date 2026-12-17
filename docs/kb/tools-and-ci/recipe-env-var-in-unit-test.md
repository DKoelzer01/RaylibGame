---
id: tools-and-ci.recipe-env-var-in-unit-test
title: Set and restore an env var inside a unit test
kind: recipe
area: tools-and-ci
topics: [unit-tests, env]
sources: ["src/space/ptllm.cpp (SetLlmCmd, UnsetLlmCmd)", "src/space/scenario.cpp (_putenv_s)", "#3101"]
paths: [src/space/ptllm.cpp, tests/unit/unit_helpers.h]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
For a test of getenv-driven behaviour use a file-local helper pair: set = `_putenv_s(name, v)` on _WIN32, `setenv(name, v, 1)`
on POSIX; unset = `_putenv_s(name, "")` on _WIN32 (an empty value removes the variable on Windows), `unsetenv(name)` on POSIX
(`ptllm.cpp` has the pair for `RAYLIBGAME_PLAYTEST_LLM_CMD`). Order inside the test: arrange everything that can ASSERT first
(an early return would leak the env), set the env, run the code under test, UNSET the env, and only then EXPECT (a failing
EXPECT does not abort, an ASSERT does). The playtester chunks (#3101) drive behaviour through RAYLIBGAME_PLAYTEST_* variables
this way. Scenarios set env through `s.env` instead (`scenario.cpp`).
