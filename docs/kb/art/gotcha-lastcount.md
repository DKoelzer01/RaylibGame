---
id: art.gotcha-lastcount
title: ArtDraw_LastCount does not prove your model drew
kind: gotcha
area: art
topics: [tests, scenarios, culling]
sources: [src/engine/artdraw.cpp:ArtDraw_Flush, src/engine/artdraw.cpp:DrawAll, src/engine/artdraw.h, "C:/Users/dewey/RaylibGame-art/build/session-handoff.md 2026-11-29 21:40"]
paths: [src/engine/artdraw.cpp, tests/scenarios/visual_art_anvil.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 e4296734 art-verify
status: draft
---
Symptom: a scenario checks `ArtDraw_LastCount() >= 1`, passes, and the shot still shows the code box (or nothing).

Cause: `ArtDraw_LastCount()` is the number of instances of **any** model the last `ArtDraw_Flush` drew after frustum
culling. Any other art model in view (a neighbouring part, a creature, an avatar) satisfies it. It is also per
view: a model behind the camera is not counted, so a threshold tuned for one camera fails from another.

What to do:
- Wait on the specific model: `art::ArtModelFor("part:x") != nullptr`.
- Use a specific counter where one exists (`Machines_WorkpiecesDrawn`, `Machines_AdaptersDrawn`,
  `Machines_PortsDrawn`, `Machines_ShaftPortsDrawn`, `Machines_LookCount`), or compare `plot->meshTriangles()` before
  and after the swap (the box leaves the plot mesh), as `visual/art-anvil` does.
- Take a `c.shot` and look at it: the shot itself checks nothing (`art.gotcha-shot-tolerance`).
