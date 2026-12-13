---
id: water.contract-colpair-kernel
title: colPair kind rules and the momentum kept-equals-sent invariant
kind: contract
area: water
topics: [fluids, kernel, momentum]
sources: [src/engine/fluidkernel.cpp:colPair, src/engine/waterfield.h:kKindMask, "#855", "#2762", "#680"]
paths: [src/engine/fluidkernel.cpp, src/engine/waterfield.h]
confidence: code-verified
supersedes: []
verified: 2026-12-13 59939ba6 kb-cards-water-terrain-3893b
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
