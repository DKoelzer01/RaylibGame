---
id: lighting.decision-lod-rulings
title: LOD, terrain cost and the Plan 11 rendering track
kind: decision
area: lighting
topics: [lod, streaming, settings, shadows, plan11, frames]
sources: ["docs/notes/decisions.md GL features and streaming (2026-11-13)", "docs/notes/decisions.md Rulings 2026-11-22 (user)", "docs/notes/decisions.md Rulings 2026-11-23 (user)", "#297", "#1610", "#1703"]
paths: []
confidence: doc-derived
supersedes: [lighting.decision-plan11-rendering-track]
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
LOD selection stays distance-based, scaled by the detail setting, no screen-space-error metric: decisions.md "Rulings 2026-11-22", LOD selection (#1603, #1607). Terrain detail Low/Medium/High/Ultra = LOD factor 2 / 2.5 / 3 / 4, default Medium: "GL features and streaming (2026-11-13)" (#297); 2.75 is named Balanced and anti-aliasing defaults to MSAA 2x: "Rulings 2026-11-23", Point-light shadows. Card: `lighting.streaming-lod`.
Far-cascade shadow caching was dropped (saves at most 0.3 ms even body-local; the every-other-frame cascade flickered, #1163): "Rulings 2026-11-23", Terrain cost (#1610). Card: `lighting.sun-shadows`.
Plan 11 rendering track (#1703): shadows, particles, creature render/cull/light, wind and network interest move to body-local space; Lighting does it, Water owns the Plan 11 core: "Rulings 2026-11-23". See `water.decision-frames-plan11`, `lighting.render-origin`.
