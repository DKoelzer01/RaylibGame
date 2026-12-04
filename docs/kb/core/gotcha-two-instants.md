---
id: core.gotcha-two-instants
title: Positions from two different instants in one computation give metre-sized jumps
kind: gotcha
area: core
areas: [core, water, space]
topics: [frames, physics, time, bodies]
sources: ["docs/notes/incidents.md Recurring patterns 4", "docs/notes/architecture.md Fly camera (#1436)", src/engine/worldtypes.h:Planetoid, "#1436", "#1460"]
paths: [src/engine/world.cpp, src/engine/frames.cpp, src/space/rocket.cpp]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
Symptom: a thing jumps metres in one step when it changes frame, docks, or when other code writes its state (16 m,
13 m, 7.5 m in Plan 11 F5; #1436, #1460).

Cause: bodies move fast (orbit and spin). The body poses advance **before** the rocket and its substeps, so a
computation that takes one position before that advance and another after it mixes two instants; the difference is a
frame of orbital motion (incidents.md pattern 4).

What to do:
- Re-express state (world <-> body-local, one frame <-> another) only at one consistent instant: after the step's last
  substep.
- When a camera or object changes its reference body or mode, carry it with the body and mode it was recorded in for
  that frame (the fly-camera fix, #1436).
- In a spec, say at which point of the step a conversion happens.
