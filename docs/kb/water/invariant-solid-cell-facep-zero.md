---
id: water.invariant-solid-cell-facep-zero
title: A solid cell's faceP stays zero for the grid's whole life; the apply pass's per-substep re-zero was redundant
kind: invariant
area: water
topics: [fluids, kernel, cpu-tick]
sources: [src/engine/fluidkernel.cpp:Grid::resize, src/engine/fluidkernel.cpp:Pass::cell, src/engine/fluidkernel.cpp:H, src/engine/fluidkernel.h, src/engine/fluid.cpp:CpuTickPersistent, src/engine/fluid.cpp:CpuTick, "#747"]
paths: [src/engine/fluidkernel.cpp, src/engine/fluidkernel.h, src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 75a02bd6 kb-cards-water-batch2-3893c
status: draft
---
`Grid::resize` zero-initialises `faceP` (one Vec4 per cell). Its only non-zero writers are the apply pass's stores past the solid early-out in `Pass::cell`: passes 0/1/3 never write `faceP`, and pass 2 returns before its stores for a solid cell. No pass clears or sets the SOLID flag (flags bit 0, `SOLID` in fluidkernel.cpp; terrain sets it when the brick's flags are built), so a cell that is solid from the Grid's setup has a `faceP` entry that stays zero for the whole life of that Grid. Not verified here: a cell that turns solid later (terrain edit on a persistent Grid) could carry a non-zero faceP from before; check how edits re-upload flags and faces before relying on the invariant for such a cell. The host only round-trips it: `br->faces` uploads to `g.faceP` at tick start and copies back at tick end (fluid.cpp, CpuTickPersistent / CpuTick), cleared on inactive transitions and zeroed on publish settle / GpuTick (water.contract-brick-kernel-state); it never writes a non-zero faceP into a solid cell. Consequence (#747): the per-substep re-zero inside the solid early-out was redundant work a bit-identical speed-up can drop. Related: `H(float)` maps +0.0f to +0.0f exactly (its subnormal branch computes nearbyint(0 * 16777216) / 16777216 = 0), so storing Vec4{} instead of H(Q) for a cell that plans nothing is bit-identical. CPU-only change; parity unaffected (water.cpu-only-fluid-sim).
