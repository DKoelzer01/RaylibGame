---
id: terrain.decisions-surface-model
title: Rulings: the surface model, overhangs, rivers and lakes
kind: decision
area: terrain
topics: [decisions, rivers, overhangs]
sources: ["decisions.md 2026-11-29", "decisions.md 2026-11-19", "decisions.md 2026-11-22", "#2516", "#999", "#641", "#547", "#1438", "#543"]
paths: [docs/notes/decisions.md]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 b5be3c6c terrain-verify
status: draft
---
- One cohesive surface model (#2516, decisions.md 2026-11-29): the river graph and features are stored with the bake, water level is decided once, waterfalls first; "below a fall the rock decides" (#641); deleting option A (#2529) waits for the user.
- Overhangs (decisions.md 2026-11-19): from a noise field, not placed features; the #999 body records the user's 2026-11-29 amendment (placed ones may exist too), which decisions.md does not yet hold. Terraces as cliffs were rejected (#543).
- Lakes are bake-native (#547, supersedes the older "3 m under / 4 m bank" lines); dry channels: `water.decision-dry-channels` (#1438).
