---
id: core.gotcha-cmake-copies-only-runtime-dlls
title: Runtime DLLs are placed next to the exe by POST_BUILD copies; CMakeLists.txt has no install or CPack rules
kind: gotcha
area: core
topics: [cmake, build, packaging, windows]
sources: [CMakeLists.txt, "#323", "#1292"]
paths: [CMakeLists.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-core-cards-3893zw
status: draft
---
CMakeLists.txt sets GAME_OUTPUT_DIR (a cache path, default the repo root) as the output directory of game.exe. On Windows two runtime files are placed next to the exe by per-target POST_BUILD copy commands: phonon.dll from deps/steamaudio, copied only when it exists at configure time (#1292), and steam_api64.dll from the SteamWorks SDK redist directory, guarded by ENABLE_STEAM (#323). The file contains no install() and no CPack commands, so the build produces no packaged layout. A new shipped runtime file that must sit next to the exe follows the same pattern: an add_custom_command(TARGET <target> POST_BUILD ...) copy_if_different into ${GAME_OUTPUT_DIR}.
