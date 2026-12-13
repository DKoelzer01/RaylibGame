---
id: progression.gotcha-contraption-plotid-keys
title: The contraption registry keys bodies by (plotId, anchor) with no body identity: plot ids repeat across planetoids
kind: gotcha
area: progression
topics: [contraption, plots, registry]
sources: ["src/engine/contraption.cpp:Contraption_Disassemble", "src/engine/contraption.cpp:Contraption_Update", "src/engine/plots.cpp", "#3839"]
paths: [src/engine/contraption.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 59939ba6 delegate-p2-3893
status: draft
---
**Symptom.** A piston extends on the wrong planetoid, or `Contraption_Disassemble` removes another body's contraption - latent today: nothing outside the registry file's own unit tests calls them yet.

**Cause.** The registry (gContraptions, src/engine/contraption.cpp, #3839) keys entries by (plotId, anchor) only: `Contraption_Disassemble` erases the first match and `Contraption_Update`'s filter is `c.plotId != pl.id`, while the struct and the `contraption` save line carry no body field. Plot ids are per-body - each planetoid numbers its plots from its own counter - so one body's update can step or disassemble another's.

**What to do.** Cite src/engine/contraption.cpp; a body-aware key (body netId with plotId and anchor) is the fix when the game loop starts calling the registry (the save-file wiring comes with C1e).
