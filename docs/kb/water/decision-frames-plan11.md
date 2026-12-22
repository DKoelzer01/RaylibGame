---
id: water.decision-frames-plan11
title: "Plan 11 body frames: Water owns the core, Lighting the rendering track"
kind: decision
area: water
topics: [frames, plan-11]
sources: ["docs/notes/decisions.md Rulings recorded 2026-11-27", "docs/notes/decisions.md Rulings 2026-11-23", "docs/notes/decisions.md 2026-11-22", src/engine/frames.h, docs/project/design/body-frames.md, "#667", "#1703"]
paths: []
confidence: doc-derived
supersedes: []
verified: 2026-12-22 031bbbcc coordinator-15
status: reviewed
---
decisions.md: Plan 11 (#667) is P1 and Water's main task (recorded 2026-11-27; it was P0 in the 2026-11-19..21 rulings, and plans.md still says P0); the rendering track (#1703) is Lighting's, Water owns the core (2026-11-23); stations become Fixed(station) frames in F5, the asteroid ship's flight in F8 (2026-11-22; that ship move is ruled, not built: src/space/ship.cpp uses no frames).
Not in decisions.md: Coriolis and centrifugal forces for anything airborne in Fixed frames; recorded in docs/project/design/body-frames.md (Decisions, question 1, user 2026-11-16) and the `Frames_Acceleration` comment in src/engine/frames.h. Card: `water.body-frames`.
