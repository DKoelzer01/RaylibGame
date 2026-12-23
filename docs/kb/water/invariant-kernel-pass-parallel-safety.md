---
id: water.invariant-kernel-pass-parallel-safety
title: "CPU kernel passes are parallel-safe: commutative atomic deltas plus previous-phase-only cross-slot reads"
kind: invariant
area: water
topics: [fluids, kernel, jobs, determinism]
sources: [src/engine/fluidkernel.cpp:RunPass, src/engine/fluidkernel.cpp:Substep, "#747"]
paths: [src/engine/fluidkernel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1d40db8b kb-factcheck-3893-g1
status: draft
---
Within one pass (`RunPass`, or a `TickFused` phase; fluidkernel.cpp) slots run concurrently. Bit-determinism rests on: (a) cross-slot writes inside a pass are atomic and order-free: `__atomic_fetch_add/sub/or` on `g.delta`, `g.dem`, `g.cap`, `g.flux`. Known gap: `askAbove` ORs a wake bit atomically into another slot's `g.flags`, but in the same pass (pass 1) the owning slot writes that word with plain `|=`, so a bit can be lost (found by reading, not reproduced); (b) cross-slot reads (`inC`, `faceN`, `faceP`, `delta`, `dem`, `cap`) see data written by the host or an earlier pass, fenced by the per-pass barrier; (c) a slot's cells all run on one thread, so per-slot state (`outC`, `gmask` via `markWet`, `sinkOut`, `pairCode`, `carry`) needs no atomics.

Pass structure: pass 0 reads `g.a` writes `g.b`; passes 1/2/3 read `g.b` write `g.a`; `Substep` order fall(0) -> plan(1) -> [move-columns(3), only when `p.columns && !quarter`] -> apply(2).

A refan-out or pass fusion must preserve the phase order, one thread per slot within a phase, and commutative-or-read-only cross-slot effects inside a phase; breaking any breaks fluid determinism. See `water.fluid-step`.
