---
id: space.gotcha-settings-cwd-relative
title: settings.txt and saves/ are relative to the working directory; there is no user-data folder
kind: gotcha
area: space
topics: [settings, saves, files]
sources: ["src/space/menus.cpp:Settings_Load", "src/space/menus.cpp:Settings_Save"]
paths: [src/space/menus.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
The game opens `"settings.txt"` with a bare relative `fopen` (src/space/menus.cpp), and saves/ is also cwd-relative; there is no AppData or XDG lookup.
A new file-based feature (e.g. a models/ folder) should follow that convention. Adding the first per-user data directory is a design decision, not a silent
addition. It also means scenarios and runner jobs share whatever saves/ is in their cwd.
