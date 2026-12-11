---
id: tools-and-ci.invariant-cmake-globs
title: New .cpp files in src/engine, src/space and tests/scenarios need no CMake edit
kind: invariant
area: tools-and-ci
topics: [build, cmake, unit-tests]
sources: ["CMakeLists.txt:GAME_SOURCES", "CMakeLists.txt:SCENARIO_SOURCES", "CMakeLists.txt:UNIT_SCAN"]
paths: [CMakeLists.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
CMakeLists.txt globs with CONFIGURE_DEPENDS: `src/engine/*.cpp` (recursive), `src/space/*.cpp` (the game target), `tests/scenarios/*.cpp` (scenarios)
and `src/engine`+`src/space` for the unit-test scan (files containing an `#ifdef RAYLIBGAME_UNIT_TESTS` block go into game_tests). A new file in these
folders needs no CMakeLists or source-list edit; the glob re-runs on the next build. A spec or card that says "register the new .cpp in the build" is wrong
here. A new file with a test block only enters game_tests after that re-configure, so do not edit CMakeLists.txt to make it appear. (Other source folders: check the CMakeLists first.)
