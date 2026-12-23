---
id: water.invariant-pass2-flag-writes-defer-safe
title: The apply pass's flag and wet-mask writes can be deferred to a per-slot flush (order-free ORs, nothing reads them mid-pass)
kind: invariant
area: water
topics: [fluids, kernel, jobs, determinism]
sources: [src/engine/fluidkernel.cpp:Pass::cell, src/engine/fluidkernel.cpp:FlushFlagFixup, src/engine/fluidkernel.cpp:RunPass, src/engine/fluidkernel.cpp:Substep, "#747"]
paths: [src/engine/fluidkernel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1d40db8b kb-factcheck-water1-3893
status: draft
---
The apply pass (pass 2, `Pass::cell` past the solid early-out) makes seven flag writes: `g.flags[slot] |= 1u` (changed) in the column and face branches, `g.flags[slot] |= 1u << (1 + face)` (wake edge, no-neighbour case), and `markWet` (`g.gmask` bit) in four places (quiet and normal, column and face). All are `|=` into the slot's own word, so they commute. Nothing in fluidkernel.cpp reads `g.flags` (only `|=` and `__atomic_fetch_or` writes exist); within fluidkernel.cpp's runners `g.gmask` is read where the wet groups are built (`BeginTick`, `Substep`, `TickFused`), and the host (fluid.cpp) also reads it after the tick into `Brick::cpuMask`, the next tick's skip history; both reads come after the apply pass that marked it has finished. So the writes can be queued and applied after the slot's cell loop with identical results.

Why it is race-free: one slot's cells run on one thread (`RunPass` splits list positions `i += parts`; the fused runner's phase units do the same with `i += W`), so a `thread_local` pending list needs no atomics, and flushing after the slot's cell loop leaves it empty for the next slot. Switch: `RAYLIBGAME_FLUID_FLAG_FIXUP=1` (default off), read per `Substep` and per fused-runner group like `gApplyFast`. Every runner that calls `Pass::cell` for pass 2 must flush after each slot (`RunPass` and the fused runner's apply phase); a runner that pushes without flushing leaves wake bits and the dry-cell skip's wet marks queued, to be lost or applied to another slot by a later flush. Guard tests: `FluidKernel.FlagFixupSplitIsBitIdentical`, `FluidKernel.FlagFixupDeferralMatchesDirectWrites`, `FluidStateHash.FlagFixupLeavesTheStateHashUnchangedOnBothPaths`. See `water.invariant-kernel-pass-parallel-safety`.
