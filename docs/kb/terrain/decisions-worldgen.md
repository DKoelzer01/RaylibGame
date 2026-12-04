---
id: terrain.decisions-worldgen
title: Rulings: terrain v2, bake values, biomes, underground
kind: decision
area: terrain
topics: [decisions, erosion, biomes, caves]
sources: ["decisions.md 2026-11-27", "decisions.md 2026-11-28", "#1964", "#1884", "#2039", "#2032", "#1474", "#1465"]
paths: [docs/notes/decisions.md]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 b5be3c6c terrain-verify
status: draft
---
- Terrain v2 option B is the default, with guessed values to confirm (decisions.md 2026-11-27, #1964); hillslope about 15, not 40 (#1884); ponds on B from the 50 m routing (#2039, coordinator default, revertible).
- Biomes grow 2-3x as variants of today's types, with per-biome tints (#1964, #2032); the bake and the biome choice are coupled (#1989, #1990).
- Underground: depth bands shallow 25-250 m, middle 250-500 m, deep 500 m to the mantle (#1465); gems only from natural formations, with CPU/GPU parity (2026-11-28, #1474).
