---
id: lighting.decision-render-rulings
title: Rendering rulings: sun shadows, light grid, point-light shadows, translucent ground, style
kind: decision
area: lighting
topics: [shadows, lights, caves, translucency, style]
sources: ["docs/notes/decisions.md World and rendering Shadows (2026-11-12)", "docs/notes/decisions.md Rulings 2026-11-23", "docs/notes/decisions.md Rulings 2026-11-24 (user)", "docs/notes/decisions.md Translucent ground (user, 2026-11-30, #2581)", "docs/notes/decisions.md Art overhaul and content workflow (user, 2026-11-29, #2450)"]
paths: []
confidence: doc-derived
supersedes: [lighting.decision-shadow-style, lighting.decision-light-rulings, lighting.decision-translucent-ground]
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
Sun shadows: two cascades (+-32 m, +-200 m, 2048 px, PCF), grass casts none: decisions.md "World and rendering", Shadows (2026-11-12); the code has since added a third, wide cascade (`lighting.sun-shadows`). The low-poly style stays: "Art overhaul and content workflow (2026-11-29, #2450)".
Lights: static lights spread through a 1 m coloured grid, held and moving lights stay point lights, cube shadows only for the held light (creatures and players cast them), ranges candle ~6 m / torch ~12 / lamp ~20 / big ~30 are GUESS: "Rulings 2026-11-23" (Light grid #1739, Point-light shadows #1576); sky light through cave mouths into the grid is deferred (#1765): "Rulings 2026-11-24 (user)", Lighting. Cards: `lighting.light-grid`, `lighting.local-lights`.
Translucent terrain (the mana field) only fills air; the ground under and beside it keeps its shape and material: "Translucent ground (user, 2026-11-30, #2581)". Card: `lighting.translucent-queue`.

User, 2026-12-09 (answering the miplands research, #3331): add TAA for low-end machines, tied to #1924 together with a render-scale option (overrides "TAA is not planned"); build a sky-visibility and rock-enclosure 3D volume as the design for the cave light #1765 (bounce light #1013 and point-light shadows #1576 follow only if captures convince). Recorded in decisions.md "TAA and render scale". Cards: `lighting.taa`, `lighting.render-scale`.
