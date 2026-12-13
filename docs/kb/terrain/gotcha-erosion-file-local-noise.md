---
id: terrain.gotcha-erosion-file-local-noise
title: erosion.cpp's ValueNoise and Hash3 are file-local: a test in another file must use SimplexNoise::noise
kind: gotcha
area: terrain
topics: [erosion, noise, tests, worldgen]
sources: [src/engine/erosion.cpp:ValueNoise, src/engine/erosion.cpp:Hash3, src/engine/SimplexNoise.h:noise, CMakeLists.txt:ENGINE_SOURCES]
paths: [src/engine/erosion.cpp, src/engine/SimplexNoise.h, CMakeLists.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-13 kb-progression-terrain-cards-3893d
status: draft
---
**Symptom.** A unit test written in another file calls `ValueNoise` or `Hash3` from src/engine/erosion.cpp and does not compile or link.

**Cause.** Both sit in erosion.cpp's anonymous namespace: file-local, not exported. The noise the rest of the engine - and any test - can call is `SimplexNoise::noise` (src/engine/SimplexNoise.h), static overloads for one to four dimensions.

**What to do.** Test file-local helpers from inside the file's own `RAYLIBGAME_UNIT_TESTS` block (erosion.cpp already has one); a test elsewhere that needs noise uses `SimplexNoise::noise`. Linking is not the obstacle: the engine library globs `src/engine/*.cpp` (CMakeLists.txt, `ENGINE_SOURCES`), so erosion.cpp and its in-file tests are already in game_tests.
