---
id: space.gotcha-save-state-before-reset
title: "Saved lines must not depend on whether a *_Reset ran"
kind: gotcha
area: space
topics: [saves, scenarios]
sources: ["src/space/caravan.cpp:Caravan_Save", "src/space/main.cpp:StartNewWorld", "src/space/gamesave.cpp:GameSave_Register", "tests/scenarios/saves_roundtrip.cpp", "#3781"]
paths: [src/space/caravan.cpp, src/space/gamesave.cpp, src/space/main.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1bfc52a7 kb-review
status: draft
---
A fresh world starts with `StartNewWorld(world, false, ..)`, which skips the `*_Reset` calls; every load runs them
(`loadExtrasHook`). State a reset fills from a data table (the caravan stock) is empty before the first load and full after
it, so `saves/roundtrip` sees the second save gain lines. Gate such lines on the state that makes them meaningful
(`Caravan_Save` writes `caravan_good` only during a visit), not on the table being loaded.
