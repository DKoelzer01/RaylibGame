---
id: water.contract-colpair-kernel
title: colPair kind rules and the momentum kept-equals-sent invariant
kind: contract
area: water
topics: [fluids, kernel, momentum]
sources: [src/engine/fluidkernel.cpp:colPair, src/engine/waterfield.h:kKindMask, "#855", "#2762", "#680", "src/engine/fluidkernel.cpp:Pass::cell", "#747"]
paths: [src/engine/fluidkernel.cpp, src/engine/waterfield.h]
confidence: code-verified
supersedes: []
verified: 2026-12-13 75a02bd6 kb-cards-water-batch2-3893c
status: draft
---
`colPair` (fluidkernel.cpp) plans one column pair's move per substep. Kind rules (bits: `kKindMask` in waterfield.h;
the grid word packs fill, flags, target, shut per cell): a `kSource`-only cell NEVER takes and gives ONLY into
`kDug` cells; a `kSource | kStatic | kSink` cell takes and is reset to its target every substep; the column's bottom
cell plans the pairs; the grid pack is written unconditionally each tick.

Momentum kept equals sent (#855, #2762): a choked pair (moved fewer units than planned) has its flow `q` recomputed
from what actually moved - kept momentum never exceeds sent. Without carry, a slow, nearly level pair (below
`kMatchPlan` units a substep and `2 * wakeUnits` of head) also drops to what it moved. With carry on, the fraction is
kept in the per-cell carry (a choked pair keeps none) and the slow-and-level clause is off. Related: advection blends
the upstream VELOCITY at this pair's depth, never more than its discharge (#680).

**Write set (#747):** `Pass::colPair` writes only `carry` at its own slot, the wake bits in `flags`, `pairCode` and atomics on `delta`/`dem`/`cap`. `Pass::neighbour`, `cellPos`, `runUp`, `stepZ` and `waterOf` are pure reads of `g.nbr`, `g.processed` and the input columns, and no pass writes `nbr`/`processed` (`RunPass` splits slots across workers, serial within a slot); they change between passes (reclassify), so precompute a bottom cell's neighbour lookups within its four pairs only - never cache `nbr`/`processed` across passes.

**Proven bit-identical skips (#747):** a wet, awake neighbour's `-x`/`-y` pair (k = 2, 3; owner false) returns 0 at the `wet && !owner` check - the down-walk and `runUp` built before it are pure reads, so returning 0 immediately is bit-identical; the largest per-cell saving in wet groups (half of every wet neighbour's pairs). In the SOLID branch the `runUp` result B is likewise unread when the cell over the wall is wet and the neighbour is not asleep. And `if (q == 0.0f) return q;` right after the advection block is bit-identical: at q = +-0.0f speed and damp are 0, fricDiv >= 1 (dt > 0, friction terms >= 0), q / fricDiv keeps the sign of +-0 and plan = 0, so both exits - the carry path's zero check and the no-carry path's plan-below-threshold return - hand q back unchanged. Advection must still run for a nonzero q, so the early-out goes after it.
