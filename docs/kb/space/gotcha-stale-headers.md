---
id: space.gotcha-stale-headers
title: Header comments in starmath.h and bodies.h describe an older stage
kind: gotcha
area: space
topics: [star, bodies, comments, docs]
sources: [src/engine/starmath.h, src/engine/bodies.h, src/engine/world.cpp:advanceBodies, src/engine/scene.cpp, "#1273"]
paths: [src/engine/starmath.h, src/engine/bodies.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1b75574b fact-check
status: reviewed
---
**Trap:** two file-top comments are out of date and contradict the code under them.

- `src/engine/starmath.h` says "Nothing calls these yet" and that the star sits at the system origin. In fact
  `advanceBodies` sets `world.sunDirection` from `Star_SunDirection`, scene.cpp computes `sunEclipse` from
  `Star_VisibilityMany` (both only when `Star_Active()`: `RAYLIBGAME_STAR=1` and a configured star), and in stage 1 the star circles Terra, which stays at the origin (`space.star`).
- `src/engine/bodies.h` lists the kinds as asteroid, planet, moon and ring, and says orbital motion arrives in a later
  step. In fact `ParseBodyDef` reads `star`, and orbits move (`PlaceBodyOnOrbit`).

Also stale: `stationvolumes.h` says the air model (stationair.h) "gets one module per room"
(`space.gotcha-stationair-unwired`); the `BodyKind` comment in bodies.h says saves keep kind numbers
(`space.invariant-append-only-kinds`).

**What to do:** take behaviour from the functions (`code_body`), not from these headers. Do not cite these
comments as a source. The code is right; a PR touching one of these files fixes its comment.
