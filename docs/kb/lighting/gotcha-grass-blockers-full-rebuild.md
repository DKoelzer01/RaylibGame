---
id: lighting.gotcha-grass-blockers-full-rebuild
title: "Grass blockers rescan every cell of every plot when any plot changes"
kind: gotcha
area: lighting
topics: [lighting, grass, performance]
sources: ["src/engine/world.cpp", "src/engine/world.cpp:GrassBlocker_Stats"]
paths: [src/engine/world.cpp, src/engine/world.h, src/engine/foliage.h]
confidence: code-verified
verified: 2026-12-13 kb-sim-lighting-cards-3893g
status: draft
---
**SyncGrassBlockers (src/engine/world.cpp) gates on any plot's changedCells being non-empty, then rebuilds the whole GrassBlockers snapshot from scratch.** Per plot it loops ALL of the plot's cells (cell insert; PartBlocksSky -> solid #908; shape.full -> full block; radius), then Grass_SetBlockers, then RequestRemesh per changed plot (+8.0f sky margin, #908).

**Cost.** One plot's edit rescans every cell of every plot in the world - O(world plots x cells), not O(changed cells). Called from Planetoid::draw, gated on plots && field && profile && profile->foliage (foliage worlds only, #830 #1274).

**Counters (#3564).** `GrassBlocker_Stats()` (src/engine/world.cpp; struct `GrassBlockerStats` in src/engine/world.h): `grassBlockerRebuilds` +1 per whole-snapshot rebuild (after the changedCells early return), `grassBlockerCells` += cells pushed per plot, `grassBlockerRemeshes` +1 per `RequestRemesh`; the rebuild runs in the PROFILE_SCOPE zone 'grass blockers'. `GrassBlockers` holds one entry per plot (src/engine/foliage.h).
