---
id: water.invariant-cpu-far-age-hash
title: Brick::cpuFarAge is hashed and snapshotted; the skip flags are not
kind: invariant
area: water
topics: [fluids, lockstep, determinism, cpu-tick]
sources: [src/engine/fluid.cpp:Fluid::StateHash, src/engine/fluid.cpp:Fluid::Capture, src/engine/fluid.h:FluidSnapshot, src/engine/fluid.cpp:CpuTickPersistent, "#747"]
paths: [src/engine/fluid.cpp, src/engine/fluid.h]
confidence: code-verified
supersedes: []
verified: 2026-12-17 d1cae81e lw23-kb-card-1686
status: draft
---
`Fluid::StateHash` (src/engine/fluid.cpp) hashes per brick: fill, flags, target, shut, ready, keepFill, displace, basin, reach, active, settled, idle, cpuFarAge, checkStep, flatSince, sinkRelease, blockRelease, blocked, cpuMask, check, lost, carry, press, faces. It does NOT hash the CPU-tick skip flags `cpuLodSkip`, `cpuFarSkip` or the slot bookkeeping `cpuSlot`, `cpuSlotNeeded` (scratch, like the GPU pool slots: water.contract-state-hash-lockstep). `cpuFarAge` is also copied by `Fluid::Capture`/`Fluid::Restore` (the `FluidSnapshot` in src/engine/fluid.h, the lockstep resync snapshot; no save-format change). Why: the far-skip rule reads it (`cpuFarAge % 4 != 0` in `CpuTickPersistent` and `CpuTick`), and the hash is what lockstep peers compare. So any redesign of the CPU tick's scan loops must keep `++cpuFarAge` for every ready+active brick on both paths; dropping it or changing when it steps changes the hash and the snapshot round trip (TEST FluidSnapshot.RoundTripRestoresStateHash). **Not:** changes to the skip flags or slot assignment alone do not touch the hash.
