---
id: water.gotcha-colapply-clamp-drop
title: colApply absorbs a neighbour's over/under amount and its final clamp can silently drop it
kind: gotcha
area: water
topics: [fluids, kernel, column-flow, mass-conservation]
sources: [src/engine/fluidkernel.cpp:Pass::colApply, "#4166"]
paths: [src/engine/fluidkernel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-17 d1cae81e lw23-kb-card-1713
status: draft
---
`FluidKernel::Pass::colApply` (src/engine/fluidkernel.cpp:658-676) computes a cell's new fill from the column flows: `nf = clamp(F(c) + g.delta[gi], 0, cap)` with `cap = max(CAP(c), F(c))` — a cell already over its room keeps the excess (this was reachable on the old GPU twin, where a CPU change could be placed by a mirror a tick old; the GPU twin is deleted, #4907). On the CPU kernel no cell is over its room.

It then absorbs two neighbours, each only when that neighbour is processed and not SOLID. The cell below b (`bl`): `over = F(b) + g.delta[bl] - max(CAP(b), F(b))`, added to `nf` when `over > 0` (and `nf == 0` takes `b`'s kind). The cell above a (`ab`): `under = F(a) + g.delta[ab]`, added when `under < 0` (c covers a's shortfall). It returns `clamp(nf, 0, cap)`.

Gotcha: the absorption is pairwise zero-sum only while the absorbing cell can hold it; the final clamp silently drops the part of `nf` above `cap` or below 0, with no counter or ledger trace. Over direction: `c` at `cap` absorbs `over` and the clamp clips it away — mass vanishes. The excess is meant to propagate up a chain of full cells; the chain's top drops the remainder, and a SOLID cell above stops the propagation. Under direction: `under` driving `nf` below 0 makes the clamp at 0 floor c at empty instead of negative — that direction creates mass.

Pass 3's limiter (fluidkernel.cpp:738-741) and colPair's choke (fluidkernel.cpp:632) only ever move LESS than planned: both write the giver's and taker's side with the same `units` — colPair's quarter branch writes `g.delta` at 641-642, its default path writes `g.dem` at 650-651 that pass 3 converts to `g.delta` at 743-744 — so they cannot lose units; colApply's two absorptions are the kernel's asymmetric application sites. #4166 (the CPU river+structures bench losing fill units) is the case that led here.

What to do: when a rig's mass changes, check colApply's absorptions first — an absorbed amount that does not fit the absorbing cell is dropped without a trace.
