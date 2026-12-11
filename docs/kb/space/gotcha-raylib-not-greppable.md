---
id: space.gotcha-raylib-not-greppable
title: raylib is a FetchContent dependency - a 0-hit code_grep proves nothing about its API
kind: gotcha
area: space
topics: [raylib, lookups]
sources: ["CMakeLists.txt FetchContent_Declare(raylib)", "src/space/recorder.cpp", "#3218"]
paths: [CMakeLists.txt]
confidence: session-claim
supersedes: []
verified: 2026-12-10 e832bc73 kb-review
status: draft
---
raylib 5.5 is fetched by CMake (`FetchContent_Declare(raylib ...)`), so its sources are not in the repository or in the
code index: `code_grep` for a raylib function (e.g. `EncodeDataBase64`) returns 0 hits even when it exists. Do not read a
0-hit result as "raylib lacks X" and do not escalate on it: check raylib 5.5's public API (raylib.h) from memory, and let a
build of the new file be the proof. In-repo use to copy: src/space/recorder.cpp includes <raylib.h> and calls
`LoadImageFromScreen`. See `core.build-targets` for the targets.
