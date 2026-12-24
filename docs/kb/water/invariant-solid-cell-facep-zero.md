---
id: water.invariant-solid-cell-facep-zero
title: "A solid cell's faceP is zero when the kernel steps; the apply pass's per-substep re-zero was redundant"
kind: invariant
area: water
topics: [fluids, kernel, cpu-tick]
sources: [src/engine/fluidkernel.cpp:Grid::resize, src/engine/fluidkernel.cpp:Pass::cell, src/engine/fluidkernel.cpp:H, src/engine/fluidkernel.h, src/engine/fluid.cpp:CpuTickPersistent, src/engine/fluid.cpp:CpuTick, src/engine/fluid.cpp:Classify, "#747"]
paths: [src/engine/fluidkernel.cpp, src/engine/fluidkernel.h, src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1d40db8b kb-factcheck-3893-g1
status: draft
---
`Grid::resize` zero-initialises `faceP` (one Vec4 per cell). Its only non-zero writers are the apply pass's stores past the solid early-out in `Pass::cell`: passes 0/1/3 never write `faceP`, and pass 2 returns before its stores for a solid cell. No pass clears or sets the SOLID flag (flags bit 0, `SOLID` in fluidkernel.cpp); in the game `Classify` sets it, from terrain and build parts. A cell that turns solid later does so by reclassification, and `Classify` clears `br->faces` and sets `upload`, so the next CPU tick packs zeros into that brick's `faceP`. Otherwise the host round-trips it: `br->faces` uploads to `g.faceP` (zeros when empty), and is read back every tick by the default `CpuTick`, by `CpuTickPersistent` only with columns off. It is cleared on inactive transitions and publish settle (water.contract-brick-kernel-state). Consequence (#747): the per-substep re-zero inside the solid early-out was redundant work a bit-identical speed-up can drop. Related: `H(float)` maps +0.0f to +0.0f exactly (its subnormal branch computes nearbyint(0 * 16777216) / 16777216 = 0), so storing Vec4{} instead of H(Q) for a cell that plans nothing is bit-identical. The fluid sim is CPU only (water.cpu-only-fluid-sim).
