# Water kernel vectorising (#747)

Where the CPU fluid kernel spends its time, what already skips work, and the cheap wins still open.
Line ranges verified on staging; re-check them after big edits to src/engine/fluidkernel.cpp or src/engine/fluid.cpp.

## Pass order and cost

Per substep, `Substep` (src/engine/fluidkernel.cpp:973-1012) runs the passes in this order
(fluidkernel.cpp:1008-1011): fall (pass 0), plan (pass 1), then - when columns are on and not
quarter - the column pairs' scaled move (pass 3, #680), then apply (pass 2).

- Fall (pass 0): Jacobi relaxation, cells independent. 12.8 ms on the -O3 dam bench (UNVERIFIED: the worker's
  figure; no card or PR records it, re-measure before relying on it).
- Plan (pass 1): `colPair` (fluidkernel.cpp:450-627) plans each column pair's flow, walking each
  column's run with `runUp` (fluidkernel.cpp:375-403).
- Apply (pass 2): the biggest cost, about 17 ms of the 36 ms/tick on the -O3 dam bench (UNVERIFIED, as
  above). `colApply` (fluidkernel.cpp:630-648) updates each cell from the planned flows, inside `Pass::cell`
  (fluidkernel.cpp:649-876).
- Move (pass 3): the column pairs' scaled move (#680).
- The tick driver is `CpuTick` (src/engine/fluid.cpp:3244-3412). `RunPass`
  (fluidkernel.cpp:886-917) splits the slot list across workers and walks each slot's cells in
  64-cell groups, skipping dry groups through `g.gon` (#747 dry-cell skip).

## Work already skipped

- Apply early-outs (#4072; `gApplyFast`, fluidkernel.cpp:38; `RAYLIBGAME_FLUID_APPLY_FAST=0`
  restores the old path).
- `headNow` neighbour reuse (#4065; fluidkernel.cpp:121-157, the `gnOf`/`pnOf`/`faceOf` arrays,
  bit-identical; test `FluidKernel.HeadNowReuseKeepsTheSimHash`, fluidkernel.cpp:1672).
- Ring trim (#4063), flat sleep (#4007), film evaporation (#4054), steady bricks (#674).

## Cheap wins still open

Ranked by gain per line changed:

1. Row-loop restructure of pass 0 - `RunPass` (fluidkernel.cpp:886-917, the slot split and the
   dry-group cell loops) and the pass-0 body of `Pass::cell` (fluidkernel.cpp:649-876); fall itself
   is `Pass::fall` (fluidkernel.cpp:194-198) via `downFlux` (fluidkernel.cpp:84-91). Cells are
   independent, so this is the biggest structural win.
2. Branch-free `downFlux` - fluidkernel.cpp:84-91: five early returns, all pure functions of the
   two packed words; maskable.
3. Flag fix-up split - `colApply` (fluidkernel.cpp:630-648) and `markWet`
   (fluidkernel.cpp:878): separate the rare flag writes from the per-cell fill update so the
   fill loop stays vectorisable.
4. Fill/flag SoA split - over the packed cell word (fluidkernel.cpp:39-45, below); days of work, GUESS
   1.2-1.6x.

## SIMD blockers

- Packed cell word (fluidkernel.cpp:39-45): fill bits 0-7, flags 8-15, shut/ground 24-31 in one
  uint32; every field access is a shift and a mask.
- Per-cell branches in `downFlux` (fluidkernel.cpp:84-91), `upMove` (fluidkernel.cpp:161-193) and
  `headNow` (fluidkernel.cpp:121-157).
- `neighbour()` branches at brick faces (fluidkernel.cpp:65-75).
- Shared-word read-modify-write: flags, flux, sinkOut.
- Scatter into aux arrays (g.delta, carry, prN).

## Options

- A: the cheap wins above first, measure at -O3.
- B: restructure pass 0 into x-rows of 16 behind `RAYLIBGAME_FLUID_FALL_VEC`; classify the new
  switch in `FluidSimSwitchAudit` (fluid.cpp:6447-6489) and docs/notes/fluid-sim-switches.md.
- C: B plus a fill/flag SoA split (days, GUESS 1.2-1.6x).

## Switch audit (verified: no gap)

`FluidSimSwitchAudit` (fluid.cpp:6447-6489) scans all three sim files - fluid.cpp, fluidkernel.cpp
and fluidkernel.h - and `Fluid_SimSwitches()` (fluid.cpp:5076) already lists the sim-affecting
switches fluidkernel.h reads (RAYLIBGAME_FLUID_PRESSURE, RAYLIBGAME_FLUID_SHARE_INT, FLUID_CARRY,
FLUID_DAMP, FLUID_COLUMNS, FLUID_NOADVECT and others). Any new vectorising switch goes in both
lists and a row in docs/notes/fluid-sim-switches.md.
