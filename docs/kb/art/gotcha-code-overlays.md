---
id: art.gotcha-code-overlays
title: Code still draws over a part's .glb: leave room for the moving bits, lamps and pipes
kind: gotcha
area: art
topics: [machines, multiblock, overlays, blender]
sources: [src/space/machinemodels.cpp:DrawLive, src/space/machinemodels.cpp:TopReach, src/space/multiblockmodels.cpp, src/space/rotationmodels.cpp, resources/data/models.txt, "C:/Users/dewey/RaylibGame-art/build/session-handoff.md 2026-11-29 23:30"]
paths: [src/space/machinemodels.cpp, src/space/multiblockmodels.cpp, src/space/rotationmodels.cpp]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 e4296734 art-verify
status: draft
---
Symptom: a new model has a lamp, door, drum or wheel baked in, and in game a second one is drawn on top.

Cause: a `.glb` replaces only the static casing. Still code-drawn over it (models.txt's comments name them per model):
- `DrawLive` (machinemodels.cpp): door and crucible glow, embers, hammer head, grinder wheels, drums, fans,
  drill strings, screens, a snare's catch, essence in a tank.
- `src/space/rotationmodels.cpp`: whatever turns (flywheel, blade, camshaft, paddles, runner stone).
- `src/space/multiblockmodels.cpp`: status lamps on controller and hatch faces. Lamps sit at the face centre (handoff): a fitting keeps the
  centre clear and carries no lamps.
- Smoke and flame particles (`art.gotcha-smoke-not-turned`).

What to do: read the part's case in `DrawLive`, `DrawMachine` and `TopReach` first; model the body without those
bits. A new moving bit goes in `DrawLive`, or is a clip driven by the machine look (`art.machine-part-art`).
