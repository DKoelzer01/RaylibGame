---
id: water.deadend-dry-cell-pass2-skip
title: "Ruled out: skipping pass-2 (apply) work for dry cells is not bit-identical"
kind: deadend
area: water
topics: [fluids, kernel, cpu-tick]
sources: [src/engine/fluidkernel.cpp:Pass::cell, src/engine/fluidkernel.cpp:Pass::colPair, src/engine/fluidkernel.cpp:Substep, src/engine/fluidkernel.cpp:TickFused, src/engine/fluidkernel.cpp:BeginTick, "#747", "#2291", "#2292"]
paths: [src/engine/fluidkernel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 kbpilot-w3
status: draft
---
Idea: as a bit-identical speed-up of the CPU fluid kernel (#747), skip the pass-2 (apply) work for a cell whose fill is 0 (dry).

Tried and ruled out: two things a dry cell still needs every substep are dropped. (1) Stale faceP: pass 2 rewrites a dry cell's `g.faceP[gi]` to zero every substep - in column-flow mode the apply branch stores `g.faceP[gi] = H(g.faceN[2*gi])` before the quiet early-out, and pass 1 leaves `faceN` zero for a cell that plans nothing; in the old face-flow mode the `quiet` early-out (`gApplyFast`, default on) zeroes `g.faceP[gi]`. The solid early-out no longer re-zeroes: that redundant write was dropped bit-identically (#747, water.invariant-solid-cell-facep-zero). A cell that went wet earlier and is dry now would keep its non-zero faceP if its pass-2 work were skipped, and `Pass::colPair` reads the faceP of the cell below and of neighbours - a stale non-zero faceP on a dry neighbour changes the column pair's plan for the wet cell above it. The wet-to-dry rewrite is not redundant. (2) Kind bookkeeping: when column flow fills a dry cell, the apply pass sets the cell's kind from the overflow pushed up from the cell below (`colApply`), else from `kindForColumn` (water.gotcha-column-stale-kind, #2291/#2292); a dry cell skipped in pass 2 never receives that write path's bookkeeping.

What is left: the safe dry-cell win is the existing dry-group skip (gmask/gon, set in `Substep` and `TickFused`): whole 64-cell groups with no wet cells and no wet borders are skipped. The remaining per-cell cost inside wet groups cannot be skipped for dry cells without the two behaviour changes above.

Refinement (#747): the unconditional skip stays ruled out, but a guarded skip IS bit-identical. The guard must cover every pass-2 write, including film evaporation: `filmEvapUnits` (20 at 0.25 m cells) is a higher threshold than water's `minSpread` (10; lava's 40 is higher still), so a cell above `minSpread` can still be zeroed. The guard is the `quiet` test in the apply-pass cell code (fluidkernel.cpp, `gApplyFast`, switch `RAYLIBGAME_FLUID_APPLY_FAST`, default on; `=0` restores the old path). It is on staging (merged from PR #4072).

Refinement (a finer skip than the group, #747): any skip stays bit-identical only while every write target is woken. `delta`/`dem`/`cap` reset asymmetrically: pass 0 zeroes a cell's own `delta`/`dem`/`cap` only for non-solid cells the pass runs; `BeginTick` zeroes `delta` for every slot in range (`colApply` reads the cells over and under a head unconditionally) but never `dem`/`cap`, so a cell left out of pass 0 keeps whatever `colPair` last added. A skip finer than the group must therefore wake the whole run range, not a six-neighbour halo: `runUp` walks up to 64 rows (up to four bricks, via `stepZ`), so a run top and its head can sit far above the cell that changed. Heads, spill takers and dry-floor takers are the other targets (see `water.subsystem-dry-cell-groups`).
