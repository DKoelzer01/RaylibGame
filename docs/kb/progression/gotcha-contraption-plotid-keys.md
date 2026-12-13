---
id: progression.gotcha-contraption-plotid-keys
title: The contraption registry keys bodies by (plotId, anchor) with no body identity: plot ids repeat across planetoids
kind: gotcha
area: progression
topics: [contraption, plots, registry]
sources: ["src/engine/contraption.cpp:Contraption_Disassemble", "src/engine/contraption.cpp:Contraption_Update", "src/engine/plots.cpp", "#3839", "src/space/main.cpp:Contraption_UpdateWorld", "#4128"]
paths: [src/engine/contraption.cpp, src/space/main.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 kb-prog-uiux-cards-3893h
status: draft
---
**Symptom.** A piston extends on the wrong planetoid, or `Contraption_Disassemble` removes another body's contraption - the caller path exists: main.cpp's sim step calls `Contraption_UpdateWorld` every step (#4128), which steps `Contraption_Update` for every plot of every loaded planetoid, and Update calls `Contraption_Disassemble` for a body whose anchor cell died. The collision stays latent only because no game code calls `Contraption_Assemble` yet, so the registry is always empty in-game.

**Cause.** The registry (gContraptions, src/engine/contraption.cpp, #3839) keys entries by (plotId, anchor) only: `Contraption_Disassemble` erases the first match and `Contraption_Update`'s filter is `c.plotId != pl.id`, while the struct and the `contraption` save line carry no body field. Plot ids are per-body - each planetoid numbers its plots from its own counter - so one body's update can step or disassemble another's.

**What to do.** Cite src/engine/contraption.cpp; the game loop now calls the registry (through `Contraption_UpdateWorld`), so the collision goes live the moment the first game-side `Contraption_Assemble` caller lands - two loaded bodies sharing a plot id would step or disassemble each other. The body-aware key (body netId with plotId and anchor) must land with or before that (the save-file wiring comes with C1e).
