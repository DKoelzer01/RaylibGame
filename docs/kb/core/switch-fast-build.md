---
id: core.switch-fast-build
title: RAYLIBGAME_FAST_BUILD: -O1 agent builds; timing needs -O3
kind: switch
area: core
topics: [build, cmake, performance, timing]
sources: [CMakeLists.txt, "CLAUDE.md Build and run", "#1758", "#2433"]
paths: [CMakeLists.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
CMake option `RAYLIBGAME_FAST_BUILD`, default **OFF** (= Release, -O3).

ON (agent `build/check` and sandbox builds): adds `-O1` after the Release flags (the last -O wins) and defines
`RAYLIBGAME_O1_BUILD=1`, so results.json's stamp and timing metrics say "not valid: -O1" (#2433). Reason (#1758, user
2026-11-24): at -O3 about 70% of a file's compile time is optimisation, and these builds check behaviour, not speed.

OFF: playtest builds and the self-hosted runner.

Float results are the same either way (`core.fp-determinism`), so behaviour tests and bit-exact checks are valid at -O1.

Rule: a frame time, a ms gate or any perf number from an -O1 build is invalid. Timing on the PC needs
`-DRAYLIBGAME_FAST_BUILD=OFF` and a quiet slot. The option does nothing on MSVC.
