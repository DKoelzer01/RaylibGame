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
verified: 2026-12-22 24aa82a6 kb-factcheck
status: draft
---
`Survival_Update` sets `survival.invulnerable` from `LocalSession().terrainTool.creative` on every step, so in creative
writing `invulnerable = false` is undone and `health = 0` does not kill. Set `terrainTool.creative = false`, then
`survival.health = 0.0f`; the death block raises `survival.deaths` (not on a client process, which dies only when the server says).

The playtester `wait` verb does not end on death (`goto` does, with code "died"). To detect a death across a turn compare
`survival.deaths`, not `survival.dead`, which clears at the respawn about 3 s later.
