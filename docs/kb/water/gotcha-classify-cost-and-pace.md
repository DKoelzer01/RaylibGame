---
id: water.gotcha-classify-cost-and-pace
title: Classify's side effects and cost, and why the classification pace changes scenario amounts
kind: gotcha
area: water
topics: [fluids, classify, performance, scenarios, step-job]
sources: [src/engine/fluid.cpp:Classify, src/engine/fluid.cpp:InitPace, src/engine/fluid.cpp:RunJob, src/engine/fluid.cpp:Site::cell, src/engine/fluid.cpp:Fluid::PourDropped, src/engine/terraindeltas.cpp:TerrainDeltas::sample, src/engine/voxel.cpp:sampleBlock, "#3618", "#654"]
paths: [src/engine/fluid.cpp, src/engine/terraindeltas.cpp, src/engine/voxel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 af46558e kb-cards
status: draft
---
**Side effects:** `Classify` does more than set solid/open/fill: it sets `b.upload = true`, clears the brick's faces and carry (a reclassified brick starts at rest, #654) and pulls pond neighbours in via `ensure()`. Skipping a "redundant" call is not bit-identical: the skipped brick keeps face momentum and misses the upload and pull-in. Bricks queued by dig face requests are mostly fresh (`ensure()` allocates them unclassified, `RunJob` dedupes the batch), so little work is redundant anyway.

**Cost (~3-4 ms per surface brick):** about 62% is the column pass (256 columns x 16 z = 4096 `baseDensity` + `TerrainDeltas::sample`), about 30-38% the corner pass (2000-3000 points near ground), 5-8% the roof pass. Every sample point is distinct, so no sharing or memoisation inside fluid.cpp removes one (ceiling ~1.1x from shared corners). `sampleBlock` is not a drop-in: it interpolates a grid, differs from per-point `baseDensity`, and only reaches world-axis-aligned lattices (see terrain.gotcha-sampleblock-axis-aligned). A bit-identical speed-up is skipping `sample` where no delta chunk overlaps (see terrain.invariant-deltas-sample-zero).

**Pace changes scenario amounts:** `RunJob` classifies queued bricks at `InitPace(pending)` per step (see water.fluid-step). Unready bricks are invisible: `Site::cell` returns false unless `b->ready`; a pour skips unready footprint cells and the leftover after 4 widening rings goes to `Fluid::PourDropped()`; only an unready centre cell re-queues the command. A slower pace made 8 runner scenarios measure short (run 48701157788: film views, u-bend, column-records, height-surface). CPU and GPU can part if the pace readies different bricks.

**Not:** do not change the pace or add a dirty-skip to `Classify` without a runner run of the film, u-bend and pit scenarios.
