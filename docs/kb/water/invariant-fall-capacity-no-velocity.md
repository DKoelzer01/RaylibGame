---
id: water.invariant-fall-capacity-no-velocity
title: The fall pass moves capacity, not momentum: no per-cell velocity; kColComplex is the only "falling" flag
kind: invariant
area: water
topics: [fluids, falling-water, rendering]
sources: [src/engine/fluidkernel.cpp:Substep, src/engine/fluidkernel.h:kColComplex, "#1942", "#2037", "#4176"]
paths: [src/engine/fluidkernel.cpp, src/engine/fluidkernel.h]
confidence: code-verified
supersedes: []
verified: 2026-12-14 123426a8 kb-water-cards
status: draft
---
- The fall pass moves `min(fill above, room below)` - capacity-limited, no velocity and no age carried downward.
  Momentum is lateral only (carry `FLUID_CARRY`, damping `FLUID_DAMP`, advection #680): water arriving at the bottom
  of a fall is full, not fast.
- Gravity is `gRoot` (fluidkernel.h), per body (#1942); the kernel never stores a fall speed.
- `kColComplex` (fluidkernel.h enum kColNone/kColSimple/kColComplex/kColGenerated) is the only sim-side "falling
  water" flag: set when the column below is not `supported` - "hanging over an open dry cell" (fluidkernel.cpp).
  `kConfined` hold-back (#1168, #2037) is separate.
- The HF path uses `ColumnRecords` only for corner rules.
- Consequence: a simulated fall has no speed to read - derive v = sqrt(2 g h), or wait for S0 (#4176); host
  readouts show no vertical motion (`water.contract-flow-readouts`).
