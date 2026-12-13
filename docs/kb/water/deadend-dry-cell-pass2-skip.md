---
id: water.deadend-dry-cell-pass2-skip
title: Ruled out: skipping pass-2 (apply) work for dry cells is not bit-identical
kind: deadend
area: water
topics: [fluids, kernel, cpu-tick]
sources: [src/engine/fluidkernel.cpp:Pass::cell, src/engine/fluidkernel.cpp:Pass::colPair, src/engine/fluidkernel.cpp:RunSubsteps, "#747", "#2291", "#2292"]
paths: [src/engine/fluidkernel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 75a02bd6 kb-cards-water-batch2-3893c
status: draft
---
Idea: as a bit-identical speed-up of the CPU fluid kernel (#747), skip the pass-2 (apply) work for a cell whose fill is 0 (dry).

Tried and ruled out: two things a dry cell still needs every substep are dropped. (1) Stale faceP: the solid/dry early-out in `Pass::cell` re-zeroes `g.faceP[gi]` every substep of pass 2; a cell that went wet earlier and is dry now would keep its non-zero faceP, and `Pass::colPair` reads the faceP of the cell below and of neighbours - a stale non-zero faceP on a dry neighbour changes the column pair's plan for the wet cell above it. The solid-cell half of this re-zero IS redundant (water.invariant-solid-cell-facep-zero); the wet-to-dry half is not. (2) Kind bookkeeping: when column flow fills a dry cell, the apply pass sets the cell's kind from `kindFor` (water.gotcha-column-stale-kind, #2291/#2292); a dry cell skipped in pass 2 never receives that write path's bookkeeping.

What is left: the safe dry-cell win is the existing dry-group skip (gmask/gon in `RunSubsteps`): whole 64-cell groups with no wet cells and no wet borders are skipped. The remaining per-cell cost inside wet groups cannot be skipped for dry cells without the two behaviour changes above.

Refinement (#747, PR #4072): the unconditional skip stays ruled out, but a guarded skip IS bit-identical - the guard must cover every pass-2 write: `colApply`'s below/above terms (delta sign), the kind write, evaporation INCLUDING film evaporation (`filmEvapUnits` is a higher threshold than `minSpread`, so a cell above `minSpread` can still be zeroed), the wake-flag compare, `markWet` (fires exactly when `nf > 0`) and the mandatory `faceP` re-zero. The guard and its identity pin live on PR #4072's branch, not on staging.
