---
id: space.gotcha-settings-cwd-relative
title: settings.txt and saves/ are relative to the working directory; there is no user-data folder
kind: gotcha
area: space
topics: [settings, saves, files]
sources: ["src/space/menus.cpp:Settings_Load", "src/space/menus.cpp:Settings_Save"]
paths: [src/space/menus.cpp, src/space/main.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1b75574b kbs1-g2
status: draft
---
The game opens `"settings.txt"` with a bare relative `fopen` (src/space/menus.cpp), and saves/ is also cwd-relative; neither has an AppData or XDG lookup. If the working directory has no resources/, main (src/space/main.cpp) first changes it to the exe's folder or a parent that has one (#234).
A new file-based feature (e.g. a models/ folder) should follow that convention. Adding a per-user data directory for game files is a design decision, not a silent
addition. It also means scenarios and runner jobs share whatever saves/ is in their cwd.
