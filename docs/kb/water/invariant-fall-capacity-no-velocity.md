---
id: water.invariant-fall-capacity-no-velocity
title: The fall pass moves fill, not momentum: downFlux is capped by the taker's room and writes no velocity
kind: invariant
area: water
topics: [fluids, kernel, fall]
sources: [src/engine/fluidkernel.cpp:downFlux, src/engine/fluidkernel.cpp:fall, src/engine/fluidkernel.cpp:upMove, src/engine/fluidkernel.cpp:Pass::cell, resources/compute/fluid_step.comp:downFlux, "#747", "#1168", "#680", "#4179"]
paths: [src/engine/fluidkernel.cpp, resources/compute/fluid_step.comp]
confidence: code-verified
supersedes: []
verified: 2026-12-14 f7db6968 kb-water-fixups-4179
status: draft
---

**The fall pass moves fill, not momentum.**

- The vertical (fall) pass (pass 0) moves whole fill units: `downFlux` (fluidkernel.cpp:101) returns
  `min(F(u), CAP(l) - F(l))` - the fall is capped by the taker's remaining room (`Cap` = 255 - shut,
  `water.sites-bricks-cells`). Guards before the cap: neither cell SOLID, the taker processed and existing, a
  SOURCE-only taker takes nothing, a SOURCE cell falls only into a DUG one, two wet kinds never mix.
- `fall` (fluidkernel.cpp:222) adds the pressure hold-back (#1168): no fall into a cell whose confined head stands
  at or above the falling water's surface.
- The pass writes only fill and flags (outC, the zeroed delta/dem/cap, the brick-awake flag for a moving head
  (:796), the prN heads): it never writes faceP/faceN/carry. Velocity and momentum live in the horizontal column pairs only (pass 1
  stores faceN into faceP, colPair's advection blends the upstream velocity, #680;
  `water.contract-colpair-kernel`). Falling water arrives as still fill: the kernel carries no velocity for it
  (#4179 wants falls seen falling with velocity).
- `upMove` (fluidkernel.cpp:189) reuses the same fall numbers: the taker's room is `CAP - F - fallIn`, the donor
  keeps `F - its fall`; the per-substep push cap is kPushMax = 32 fill units.
- The branch-free twin `downFluxVec` (fluidkernel.cpp:110) must stay bit-identical to `downFlux` (gFallVec,
  RAYLIBGAME_FLUID_FALL_VEC, default off; exhaustive test FluidKernel.FallVecDownFluxExhaustive,
  `water.test-map-fluid-kernel-unit-tests`). The GPU twin is fluid_step.comp:139-152 (downFlux, fall): change both
  or parity breaks (`water.recipe-kernel-change`).
- The game's visible falls are a separate visual system (`water.subsystem-falls-and-mist`), driven by
  RiverNetwork::Fall, not by kernel cell state.
