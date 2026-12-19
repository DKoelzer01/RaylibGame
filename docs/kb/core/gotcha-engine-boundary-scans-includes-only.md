---
id: core.gotcha-engine-boundary-scans-includes-only
title: "engine_boundary.sh scans only #include lines, so engine files can declare game functions"
kind: gotcha
area: core
topics: [ci, static-checks, includes]
sources: [tools/ci/engine_boundary.sh, CMakeLists.txt, src/engine/debugui.cpp, "#3893"]
paths: [tools/ci/engine_boundary.sh, CMakeLists.txt, src/engine/debugui.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-core-cards-3893p
status: draft
---

Static check 14 (`tools/ci/engine_boundary.sh`, card core.engine-boundary) errors on offending `#include` lines in src/engine. Its awk scan matches only lines of the form `^[ \t]*#[ \t]*include[ \t]*[<"]`: other lines of engine files are not read. So src/engine/debugui.cpp can declare `const char* Music_Status();` at file scope — the engine calls a game function without including the game header, and the check does not see this declaration. The game definition resolves at link time: CMakeLists.txt links the game executable with `${target}_objs engine`, and game_tests with `$<LINK_GROUP:RESCAN,game_space,engine>`. core.engine-boundary says check 14 errors on offending includes; this card adds that only #include lines are read.
