---
id: ui-ux.gotcha-headless-host-no-local-player
title: "A headless host has no local player although it is the authority"
kind: gotcha
area: ui-ux
topics: [multiplayer, server, tests]
sources: ["src/space/main.cpp", "src/space/gamesave.cpp:LocalPlayer", "src/engine/headless.h"]
paths: [src/space/main.cpp, src/space/gamesave.cpp, src/engine/headless.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1bfc52a7 kb-review
status: draft
---
`--host` without `--host-draw` sets `gHeadless`, so the host has no local player: `LocalPlayer()` (gamesave.cpp,
`!Headless() && gNetRole != NetRole::Client`) is false although it is the authority. A listen host with a window has one.
Unit tests can set `gHeadless` to cover both. The switches: `ui-ux.switch-server-command-line`.
