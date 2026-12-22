---
id: space.gotcha-scenario-killing-the-player
title: "Killing the local player in a scenario: creative is invulnerable, and wait ignores death"
kind: gotcha
area: space
topics: [scenarios, survival, playtester]
sources: ["src/space/survival.cpp:Survival_Update", "src/space/ptaction.cpp", "#3099"]
paths: [src/space/survival.cpp, src/space/ptaction.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1bfc52a7 kb-review-set3
status: draft
---
`Survival_Update` sets `survival.invulnerable` from `LocalSession().terrainTool.creative` on every step, so writing
`invulnerable = false` is undone and `health = 0` alone never kills. Set `terrainTool.creative = false`, then
`survival.health = 0.0f`; the death block raises `survival.deaths`.

The playtester `wait` verb does not end on death (only `goto` returns code "died"). To detect a death across a turn compare
`survival.deaths` (only counts up), not `survival.dead`.
