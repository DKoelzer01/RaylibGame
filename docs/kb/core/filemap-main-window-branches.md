---
id: core.filemap-main-window-branches
title: main.cpp creates the game window in three branches
kind: filemap
area: core
topics: [main, window, headless, scenarios]
sources: ["src/space/main.cpp:main", "#311", "#3100", "ui-ux.switch-scenario-env-and-flags"]
paths: [src/space/main.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
`main()` sets window flags and calls `InitWindow` in exactly three branches; `SetConfigFlags` only works before `InitWindow`, so
a flag line belongs to the `InitWindow` it precedes.
1. `if (gHeadless)` (#311): `FLAG_WINDOW_HIDDEN` and a 320x180 window, only for the GL context the loaders need.
2. `else if ((!bench && !benchWindow && playNewSeconds <= 0.0) || nativeWindow)`: resizable / undecorated / highdpi (+ fullscreen
   when exclusive) at the monitor's size. This is the normal play window.
3. else, the bench/scenario path (`--bench <s>` > 0; `--bench-window`, `--play-new`, `--play-load`; scenarios reach it because
   `Scenario_PrepareArgs` injects `--bench 0.1`): `FLAG_WINDOW_UNFOCUSED` (the only use of that flag in main.cpp), then 1920x1080
   (1280x720 for `--play-new`). `RAYLIBGAME_BENCH_HIDDEN` (#3100) adds `FLAG_WINDOW_HIDDEN` right after it: such windows are then
   hidden, not only unfocused (for an AI playtester on the user's PC).
