---
id: terrain.decisions-streaming-gpu
title: Rulings: GPU requirement, lattice, LOD and streaming
kind: decision
area: terrain
topics: [decisions, streaming, lod, gpu]
sources: ["decisions.md 2026-11-13", "decisions.md Terrain detail", "#185", "#262", "#297", "#1603", "#1607", "#2581"]
paths: [docs/notes/decisions.md]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 b5be3c6c terrain-verify
status: draft
---
- OpenGL 4.3 is required; env switches are A/B tools, not fallbacks (decisions.md 2026-11-13, #185). Terrain lattice is 0.25 m; only RGN5 edits load.
- Terrain detail Low / Medium / High / Ultra = LOD factor 2 / 2.5 / 3 / 4 (#297); LOD selection stays distance-based (#1603, #1607).
- Preload ring 300 m, re-centred every 75 m, paused above 15 m/s; chunk cache 8 M vertices or 40,000 nodes (#262). Translucent ground does not blend with the ground (#2581).
