---
id: core.build-targets
title: CMake targets and options
kind: filemap
area: core
topics: [build, cmake, layout]
sources: [CMakeLists.txt]
paths: [CMakeLists.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
**Targets** (CMakeLists.txt)
| target | made from | notes |
|---|---|---|
| `raylib` | raylib 5.5 (FetchContent, GL 4.3); with `RAYLIBGAME_HEADLESS`, `src/platform/rcore_headless.c` + raylib sources | |
| `imgui` | `third_party/imgui`, `third_party/rlImGui` | vendored |
| `engine` | `src/engine/*.cpp` (recursive glob) | static library |
| `game_objs` | `src/space/*.cpp` except main.cpp | object library, shared with the tests |
| `game` | `src/space/main.cpp` + `tests/scenarios/*.cpp` + `game_objs` + `engine` | game.exe; scenarios are compiled into the exe; static link on MinGW |
| `game_version` | `cmake/game_version.cmake` | regenerates the branch + commit string at every build |
| `game_space` | the objects of `game_objs` as a static library | for the tests |
| `game_tests` | every src .cpp with a line `#ifdef RAYLIBGAME_UNIT_TESTS` + `tests/unit/unit_helpers.cpp` | GoogleTest v1.15.2; defines `RAYLIBGAME_UNIT_TESTS=1` |

**Options** (default)
- `RAYLIBGAME_FAST_BUILD` (OFF): -O1 (`core.switch-fast-build`).
- `GAME_OUTPUT_DIR` (the repo root): where game.exe goes (`core.never-overwrite-root-exe`).
- `ENABLE_GNS` (OFF), `GNS_ROOT` (`deps/gns/install`): multiplayer transport; defines `RAYLIBGAME_GNS`.
- `ENABLE_TRACY` (OFF): Tracy client v0.11.1.
- `RAYLIBGAME_HEADLESS` (ON on Linux, else OFF): the EGL / null-GL backend; defines `RAYLIBGAME_HEADLESS_PLATFORM=1`.
- `RAYLIBGAME_LOGGING` (ON), `RAYLIBGAME_LOG_MIN` (TRACE): OFF compiles every `LOG_*` macro to nothing and its
  arguments are not evaluated, so never put a side effect in a LOG argument.
- `RAYLIBGAME_RECORDER` (ON): the in-game recorder; OFF defines `RAYLIBGAME_NO_RECORDER=1`.
- `RAYLIBGAME_UNIT_TESTS` (ON): build `game_tests`.
- `USE_SYSTEM_RAYLIB` (OFF), `RAYLIB_PATH`.

Opus (FetchContent) is linked PUBLIC into `engine`; its headers have no `opus/` folder: `#include <opus.h>` (src/engine/voicecodec.cpp).

A new file under `src/engine`, `src/space` or `tests/scenarios` is picked up by the globs: no CMake edit. A new
directory, library or define is a CMake change, which `tools/ci/prereview.sh` lists for review.
