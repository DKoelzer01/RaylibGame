---
id: terrain.decisions-surface-model
title: "Rulings: the surface model, overhangs, rivers and lakes"
kind: decision
area: terrain
topics: [decisions, rivers, overhangs]
sources: ["decisions.md 2026-11-29", "decisions.md 2026-11-19", "decisions.md 2026-11-22", "#2516", "#999", "#641", "#547", "#1438", "#543", "decisions.md 2026-12-25"]
paths: [docs/notes/decisions.md]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 b86e3ffe Terrain
status: reviewed
---
**Going forward (user, 2026-12-25):** one multi-pass bake replaces run-time ground shaping. Build nothing new the old way: no landform added at run time.
Ruling: docs/notes/decisions.md "Terrain: every landform comes out of one bake, in several passes"; plan: `claude-media/notes/terrain/2026-12-25-bake-plan.md`.

- One cohesive surface model (#2516, decisions.md 2026-11-29): water level is decided once; its method of features cut at run time from stored profiles is replaced (2026-12-25); "below a fall the rock decides" (#641); deleting option A (#2529) waits for the user.
- Overhangs and undercuts have to come out of the bake, never pasted on (2026-12-25); this replaces the run-time noise field (decisions.md 2026-11-19). Terraces as cliffs were rejected (#543).
- Lakes are bake-native (#547, supersedes the older "3 m under / 4 m bank" lines); dry channels: `water.decision-dry-channels` (#1438).
