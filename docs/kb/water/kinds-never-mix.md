---
id: water.kinds-never-mix
title: A cell holds one fluid kind; kinds never mix
kind: invariant
area: water
topics: [fluids, kinds]
sources: [src/engine/fluid.cpp:TakeKind, src/engine/fluidkernel.cpp:Pass::kindFor, src/engine/fluid.h:Fluid::Kind, "docs/notes/decisions.md Generic fluids 2026-11-12", "#2291"]
paths: [src/engine/fluid.cpp, src/engine/fluidkernel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 9d9b1628 kb-factcheck
status: reviewed
---
The kind rides in flag bits 5-7 of a cell (`WaterField::kKindMask`, `CellKind`). Fluid moves only into an empty cell or a
cell of its own kind; an empty cell takes the kind of what flows in (`TakeKind` on the host; in the kernel the apply
passes, with `Pass::kindFor` / `Pass::kindForColumn` for sideways flow). So oil poured on water rests on it.

A cell with `fill == 0` may still carry an old kind in its flags: any rule that fills an empty cell must set the kind
from the giver. Forgetting it turned lava puddles to rock (`water.gotcha-column-stale-kind`).

The only interaction between kinds is lava next to water, done on the host by `CrustLava`, not in the kernels
(`water.fluid-kinds`).

If broken: fluid of one kind appears or vanishes as another. Guards against a filled cell keeping a stale kind:
`fluid/lava-water-control` (lava alone keeps its volume) and `FluidKernel.ViscousKindKeepsItsVolumeUnderColumnFlow`.
