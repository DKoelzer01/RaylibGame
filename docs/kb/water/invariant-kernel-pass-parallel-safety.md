---
id: water.invariant-kernel-pass-parallel-safety
title: CPU kernel passes are parallel-safe: commutative atomic deltas plus previous-phase-only cross-slot reads
kind: invariant
area: water
topics: [fluids, kernel, jobs, determinism]
sources: [src/engine/fluidkernel.cpp:RunPass, src/engine/fluidkernel.cpp:Substep, "#747"]
paths: [src/engine/fluidkernel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 6a4c54df kb-fold-water-flowmeter-971-976
status: draft
---
Within one `RunPass` (fluidkernel.cpp) slots run concurrently across `ParallelParts` parts and the result stays bit-deterministic because: (a) the only cross-slot writes inside a pass are `__atomic_fetch_add/sub/or` deltas on `g.delta`, `g.dem`, `g.cap`, `g.flux` (commutative, order-free); (b) every other cross-slot read (`neighbour()` inputs, `faceN`, `gon`) reads data an earlier pass wrote, fenced by the per-pass barrier; (c) a slot's cells all run on one thread, so per-slot state (`outC`, `gmask` via `markWet`, `sinkOut`, `pairCode`, `carry`) needs no atomics.

Pass structure: pass 0 reads `g.a` writes `g.b`; passes 1/2/3 read `g.b` write `g.a`; `Substep` order fall(0) -> plan(1) -> [move-columns(3), only when `p.columns && !quarter`] -> apply(2).

A refan-out or pass fusion must preserve the phase order, the per-unit strided cell order, and commutative-or-read-only cross-slot effects inside a phase - breaking any breaks factory-sim determinism. See `water.fluid-step`.
