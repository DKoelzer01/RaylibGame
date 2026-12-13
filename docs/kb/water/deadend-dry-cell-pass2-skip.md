---
id: water.deadend-dry-cell-pass2-skip
title: Ruled out: skipping pass-2 (apply) work for dry cells is not bit-identical
kind: deadend
area: water
topics: [fluids, kernel, cpu-tick]
sources: [src/engine/fluidkernel.cpp:Pass::cell, src/engine/fluidkernel.cpp:Pass::colPair, src/engine/fluidkernel.cpp:RunSubsteps, src/engine/fluidkernel.cpp:BeginTick, "#747", "#2291", "#2292"]
paths: [src/engine/fluidkernel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 98350d9f kb-water-cards-3893h
status: draft
---
Idea: as a bit-identical speed-up of the CPU fluid kernel (#747), skip the pass-2 (apply) work for a cell whose fill is 0 (dry).

Tried and ruled out: two things a dry cell still needs every substep are dropped. (1) Stale faceP: the solid/dry early-out in `Pass::cell` re-zeroes `g.faceP[gi]` every substep of pass 2; a cell that went wet earlier and is dry now would keep its non-zero faceP, and `Pass::colPair` reads the faceP of the cell below and of neighbours - a stale non-zero faceP on a dry neighbour changes the column pair's plan for the wet cell above it. The solid-cell half of this re-zero IS redundant (water.invariant-solid-cell-facep-zero); the wet-to-dry half is not. (2) Kind bookkeeping: when column flow fills a dry cell, the apply pass sets the cell's kind from `kindFor` (water.gotcha-column-stale-kind, #2291/#2292); a dry cell skipped in pass 2 never receives that write path's bookkeeping.

What is left: the safe dry-cell win is the existing dry-group skip (gmask/gon in `RunSubsteps`): whole 64-cell groups with no wet cells and no wet borders are skipped. The remaining per-cell cost inside wet groups cannot be skipped for dry cells without the two behaviour changes above.

Refinement (#747): the unconditional skip stays ruled out, but a guarded skip IS bit-identical. The guard must cover every pass-2 write, including film evaporation: `filmEvapUnits` is a higher threshold than `minSpread[kind]`, so a cell above `minSpread` can still be zeroed. The guard is the `quiet` test in the apply-pass cell code (fluidkernel.cpp, `gApplyFast`, switch `RAYLIBGAME_FLUID_APPLY_FAST`, default on; `=0` restores the old path). It is on staging (merged from PR #4072).

Refinement (tile-level skip, #747): the skip stays bit-identical only while every write target is woken. `dem`/`cap`/`delta` reset asymmetrically: pass 0 zeroes a cell's own `delta`/`dem`/`cap` only for cells the pass runs; `BeginTick` zeroes `delta` for every slot in range (`colApply` reads cells over and under a head unconditionally) but never `dem`/`cap` - a never-run cell keeps accumulating across ticks. A tile-level skip must close over the run range: a run top can sit up to four bricks above a changed tile, outside any six-neighbour halo; the wake rule walks each 1x1 column's runs up (`runUp`, crossing bricks), waking tiles holding run tops and heads plus horizontally adjacent tiles holding spill/dry-floor/head targets. The re-walk costs about as much as the plan pass for the active region; it saves only in the calm region overlapping brick sleep.
