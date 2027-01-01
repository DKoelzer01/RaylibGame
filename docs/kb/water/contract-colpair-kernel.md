---
id: water.contract-colpair-kernel
title: colPair kind rules and the momentum kept-equals-sent invariant
kind: contract
area: water
topics: [fluids, kernel, momentum]
sources: [src/engine/fluidkernel.cpp:colPair, src/engine/fluidkernel.cpp:colApply, src/engine/fluidkernel.cpp:runUp, src/engine/fluidkernel.cpp:askAbove, src/engine/waterfield.h:kKindMask, "#855", "#2762", "#680", "#747"]
paths: [src/engine/fluidkernel.cpp, src/engine/waterfield.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kbw-factcheck
status: draft
---
`Pass::colPair` (fluidkernel.cpp) plans one column pair's move per substep; a run's bottom cell plans its pairs, and a wet pair belongs to the -x / -y side's run.

**Source rules:** a `kSource` cell without `kSink` never takes. Any `kSource` cell gives only into `kDug` cells, and is reset to its target each substep. The grid word packs fill, flags, target, shut; the kind is in the `kKindMask` bits of the flags.

**Momentum (#855, #2762):** a choked pair (moved fewer units than planned) has `q` recomputed from what moved. Exception: a pair that can move no unit keeps half its `q`. Without carry, a slow, nearly level pair (below `kMatchPlan` units a substep and `2 * wakeUnits` of head) also drops to what it moved. With carry, the fraction is kept per pair (a choked pair keeps none) and that clause is off. Advection blends the upstream velocity at this pair's depth, never more than its discharge (#680).

**Cells a lateral pair changes:** a run gives from its top cell and the full cell under it (`runAvail`; `colApply` takes the top's shortfall from below); the taker's head cell takes, overflow lifted into the cell above.

**Write set (#747):** `colPair` writes its own `carry` slot and `pairCode`, wake bits in `flags` (`askAbove`: atomically, maybe another slot) and atomics on `dem` / `cap` (`delta` with `FLUID_COL_QUARTER`). No kernel pass writes `nbr` / `processed`; `fluid.cpp` rebuilds them between ticks, so never cache them across ticks.

**Bit-identical early returns (#747):** the -x / -y pair returns 0 for a wet, awake neighbour before the down-walk. `if (q == 0.0f) return q;` sits after advection, because advection can make a zero `q` nonzero.
