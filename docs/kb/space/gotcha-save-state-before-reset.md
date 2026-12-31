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
verified: 2026-12-22 24aa82a6 kb-factcheck
status: draft
---
At start-up a fresh world runs `StartNewWorld(world, false, ..)`, which skips the `*_Reset` calls; a world load runs them
(`loadExtrasHook`, set in `GameSave_Register`). State a reset fills from a data table (the caravan stock, `Caravan_Reset`) is
empty before the first load and full after it, so an ungated save line makes the second save of `saves/roundtrip` gain lines.
Gate such lines on the state that makes them meaningful (`Caravan_Save` writes `caravan_good` only during a visit), not on the
table being loaded.
