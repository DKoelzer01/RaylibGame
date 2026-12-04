---
id: lighting.gotcha-gettime-visuals-runner
title: A visual timed with GetTime() fails on the runner
kind: gotcha
area: lighting
topics: [fx, scenarios, runner, time]
sources: [src/engine/object.cpp:Chunk::setMesh, src/engine/world.cpp:SubmitTranslucentGround, src/engine/worldtypes.h:Chunk::kFieldFadeSeconds, src/engine/simclock.h:SimTime, src/space/spellfx.h:SpellFx_Update, src/space/wardfx.h:WardFx_Update, tests/scenarios/visual_mana_field.cpp, "#2840"]
paths: [src/engine/object.cpp, src/engine/world.cpp, src/engine/simclock.h, src/space/spellfx.cpp, src/space/wardfx.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
**Symptom:** a fade, dissolve or pulse passes its scenario on the PC and fails on the runner. `visual/mana-field` failed "dissolved shells freed" on staging and every branch (#2840).

**Cause:** the mana-field shell's 0.5 s dissolve (`Chunk::kFieldFadeSeconds`) was timed by the wall clock. A headless run steps the simulation faster than the wall clock (the comment in `Chunk::setMesh`), so in game time the shell had not yet dissolved when the scenario checked.

**Fix in place:** `Chunk::transFadeT0 = SimTime()`; `SubmitTranslucentGround` compares against `SimTime()`.

**What to do:** time effects with the sim clock (`SimTime()`, `SimDt()` = 1/60 s, simclock.h) or a game-time `dt` passed to an `_Update(dt)` (`SpellFx_Update`, `WardFx_Update`; main.cpp passes its `frameDt`). Use `GetTime()` only outside game time: file polling (`art::ArtModels_Poll`), log throttles, UI blink.

**Related:** `water.gotcha-fluid-time-on-runner`.
