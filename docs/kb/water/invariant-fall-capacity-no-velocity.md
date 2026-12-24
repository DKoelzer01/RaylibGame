---
id: water.invariant-fall-capacity-no-velocity
title: "The fall pass moves fill, not momentum: downFlux is capped by the taker's room and writes no velocity"
kind: invariant
area: water
topics: [fluids, kernel, fall]
sources: [src/engine/fluidkernel.cpp:downFlux, src/engine/fluidkernel.cpp:fall, src/engine/fluidkernel.cpp:upMove, src/engine/fluidkernel.cpp:Pass::cell, "#747", "#1168", "#680", "#4179"]
paths: [src/engine/fluidkernel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1d40db8b kb-factcheck-water1-3893
status: draft
---

**The fall pass moves fill, not momentum.**

- The vertical (fall) pass (pass 0) moves whole fill units: `downFlux` (src/engine/fluidkernel.cpp) returns
  `min(F(u), CAP(l) - F(l))` (0 if the taker is over its cap) - the fall is capped by the taker's remaining room (`Cap` = 255 - shut,
  `water.sites-bricks-cells`). Guards before the cap: neither cell SOLID, the taker processed and existing, a
  SOURCE-only taker takes nothing, a SOURCE cell falls only into a DUG one, two wet kinds never mix.
- `fall` adds the pressure hold-back (#1168, only with the pressure pass on): no fall into a cell whose confined head
  stands at or above the falling water's surface.
- The pass writes cell fill and kind (outC), flags (wake and awake bits), the zeroed delta/dem/cap, the prN heads and
  the flow readout of watched slots; it never writes faceP/faceN/carry. Velocity and momentum are horizontal only: in
  column mode `colPair` (pass 1) puts each pair's flow into faceN and the apply pass (pass 2) stores it into faceP;
  `colPair`'s advection blends the upstream velocity (#680; `water.contract-colpair-kernel`). Falling water arrives as
  still fill: the kernel carries no velocity for it (#4179 wants falls seen falling with velocity).
- `upMove` reuses the same fall numbers: the taker's room is `CAP - F - fallIn`, the donor keeps `F - its fall`; it
  moves at most half the excess head, and at most kPushMax = 32 fill units a substep.
- The branch-free twin `downFluxVec` must stay bit-identical to `downFlux` (gFallVec,
  RAYLIBGAME_FLUID_FALL_VEC, default off; exhaustive test FluidKernel.FallVecDownFluxExhaustive,
  `water.test-map-fluid-kernel-unit-tests`). The GPU twin was deleted (#4907); `downFlux` and `downFluxVec` are the only copies
  (`water.recipe-kernel-change`).
- The game's visible falls are a separate visual system (`water.subsystem-falls-and-mist`), driven by
  RiverNetwork::Fall, not by kernel cell state.
