---
id: core.invariant-loading-hold-pin
title: While loading, the hold block pins the player still at the spawn; one-shot events fire on the release frame
kind: invariant
area: core
topics: [player, loading, scenarios, frame-loop]
sources: ["src/space/main.cpp:11358", "src/space/main.cpp:11410", "src/space/main.cpp:15171", "src/engine/player.cpp:166", "#3133"]
paths: [src/space/main.cpp, src/engine/player.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-17 d1cae81e lw23-kb-card-1710
status: draft
---
While `loading` is true — set on a spawn, teleport or world entry (src/space/main.cpp frame loop) — `playing` is false: `Player::update` does not run and `advanceBodies` runs with dt 0. The loading hold block (src/space/main.cpp, sim-step loop) re-pins the player every frame: `player.position = body->toWorldD(loadLocal)`, velocity = the body's `surfaceVelocity`, forward/up from the body frame, or `restoreFrame` when the save carries its frame state. Release is the loading screen's `built` condition: `WorldIdle()` plus 3 load frames (a spawn load) or 0.5 s of wall clock. Consequence: from spawn to release the player is perfectly still — a test sampling a "first resting spot" in this window gets the spawn point, and one-shot per-frame events (the flyMode camera pin in `Player::update`) fire on the release frame. A scenario's load timeout is 120 s; RAYLIBGAME_LOAD_TIMEOUT_S overrides both timeouts.
