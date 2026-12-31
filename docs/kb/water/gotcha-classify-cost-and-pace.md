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
verified: 2026-12-22 9d9b1628 kb-factcheck-water2
status: draft
---
**Side effects:** `Classify` does more than set solid/open/fill: it sets `b.upload = true`, clears the brick's faces and carry (a reclassified brick starts at rest, #654) and reports faces holding pond water, whose neighbour bricks `RunJob` then pulls in with `ensure()`. Skipping a "redundant" call is not bit-identical: the skipped brick keeps face momentum and misses the upload and pull-in. Bricks queued by dig face requests are mostly fresh (`ensure()` allocates them unclassified, `RunJob` dedupes the batch), so little work is redundant anyway.

**Cost (~3-4 ms per surface brick; the shares are unverified):** about 62% is the column pass (256 columns x 16 z = up to 4096 `baseDensity` + `TerrainDeltas::sample`), about 30-38% the corner pass (2000-3000 points near ground), 5-8% the roof pass. `sampleBlock` is not a drop-in: it interpolates a grid, differs from per-point `baseDensity`, and only reaches world-axis-aligned lattices (see terrain.gotcha-sampleblock-axis-aligned). A bit-identical speed-up, not built, is skipping `sample` where no delta chunk overlaps (see terrain.invariant-deltas-sample-zero).

**Pace changes scenario amounts:** `RunJob` classifies queued bricks at `InitPace(pending)` per step (see water.fluid-step). Unready bricks are invisible: `Site::cell` returns false unless `b->ready`; a pour skips unready footprint cells and the leftover after 4 widening rings goes to `Fluid::PourDropped()`; only an unready centre cell re-queues the command. On the pace branch's run 48701157788, 8 runner scenarios newly failed (film views, u-bend, column-records, height-surface, film-alpha). The pace counts bricks, never wall time; which bricks a step readies follows the order of `pending`, so fill it in a fixed order (as `FlushEnsures` does; lockstep, state hash). Not every path does: `UpdateRiverFlow` `push_front`s while walking the `bricks` unordered_map.

**Not:** do not change the pace or add a dirty-skip to `Classify` without a runner run of the film, u-bend and pit scenarios.
