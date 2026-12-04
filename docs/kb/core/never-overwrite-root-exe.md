---
id: core.never-overwrite-root-exe
title: Never overwrite or close the user's root game.exe
kind: invariant
area: core
topics: [build, playtest, cmake]
sources: [CMakeLists.txt, "CLAUDE.md Build and run"]
paths: [CMakeLists.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
`./game.exe` in the root checkout is the user's playtest build. No agent build may write it and no agent may close it
while the user plays.

The trap: `GAME_OUTPUT_DIR` **defaults to the repo root** (`set(GAME_OUTPUT_DIR "${CMAKE_SOURCE_DIR}" CACHE PATH ...)`
in CMakeLists.txt). A new build directory configured without `-DGAME_OUTPUT_DIR=<dir>/bin` writes `game.exe` into the
checkout root.

So: every agent configure passes `-DGAME_OUTPUT_DIR=<worktree>/build/check/bin`; the agent exe is
`build/check/bin/game.exe`. Old bench or regression copies of game.exe may be stopped; the user's may not.

Only the coordinator's `playtest-build` skill installs a root exe, and only when the user says so.

If broken: the user's playtest runs an untested -O1 agent build, or their session is killed.
