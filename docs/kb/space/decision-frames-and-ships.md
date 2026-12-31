---
id: space.decision-frames-and-ships
title: Stations become station frames in F5; there is no start ship
kind: decision
area: space
topics: [decisions, frames, station, ship, camera]
sources: ["decisions.md 2026-11-22", "#667", "#1457", "#127"]
paths: [docs/notes/decisions.md]
confidence: doc-derived
supersedes: []
verified: 2026-12-22 46de9de1 coordinator-15 fact-check
status: reviewed
---
decisions.md 2026-11-22: stations become Fixed(station) frames in Plan 11 F5 with a free-fall term (built, #1457); the asteroid ship's flight moves to frames in F8 (ruled, not built: src/space/ship.cpp makes no `Frames_` calls and still anchors, `Ship::anchorBody`).
decisions.md "GL features and streaming": "There is no start ship"; the fly camera follows the body whose sphere of influence it is in, rotating with it within 2 radii (#127).
Frames rulings themselves: `water.decision-frames-plan11`.
