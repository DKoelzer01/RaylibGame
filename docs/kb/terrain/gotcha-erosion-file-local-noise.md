---
id: terrain.gotcha-erosion-file-local-noise
title: erosion.cpp's ValueNoise and Hash3 are file-local: a test in another file must use SimplexNoise::noise
kind: gotcha
area: terrain
topics: [erosion, noise, tests, worldgen]
sources: [src/engine/erosion.cpp:ValueNoise, src/engine/erosion.cpp:Hash3, src/engine/SimplexNoise.h:noise, CMakeLists.txt:UNIT_TEST_SOURCES]
paths: [src/engine/erosion.cpp, src/engine/SimplexNoise.h, CMakeLists.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-13 9be6fe77 kb-progression-terrain-cards-3893d
status: draft
---
**Symptom.** A unit test written in another file calls `ValueNoise` or `Hash3` from src/engine/erosion.cpp and does not compile or link.

**Cause.** Both sit in erosion.cpp's anonymous namespace: file-local, not exported. The noise the rest of the engine - and any test - can call is `SimplexNoise::noise` (src/engine/SimplexNoise.h), static overloads for one to three dimensions.

**What to do.** Test file-local helpers from inside the file's own `RAYLIBGAME_UNIT_TESTS` block (erosion.cpp already has one); a test elsewhere that needs noise uses `SimplexNoise::noise`. game_tests (CMakeLists.txt, `UNIT_TEST_SOURCES`) compiles again, with `RAYLIBGAME_UNIT_TESTS` defined, every src/engine and src/space .cpp that has a top-level `#ifdef RAYLIBGAME_UNIT_TESTS` block, so erosion.cpp's in-file tests already run there; re-run cmake after adding the first block to a file.
