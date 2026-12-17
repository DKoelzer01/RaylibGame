---
id: water.contract-flow-readouts
title: Host-side water measurement: readouts, drawn-current publish gates, spring cadence, ledger causes
kind: contract
area: water
topics: [api, fluids, cpu-tick, ledger, rendering]
sources: [src/engine/waterfield.h:Brick::flow, src/engine/fluid.cpp, "#677", "#695", "#3650", "#540"]
paths: [src/engine/waterfield.h, src/engine/fluidkernel.h, src/engine/fluid.cpp, src/engine/fluid.h]
confidence: code-verified
supersedes: []
verified: 2026-12-14 123426a8 kb-water-cards
status: draft
---
- `Brick::flow` (waterfield.h): the drawn current - per column (x + 16 y), the solver's surface flow east and north
  in cm/s (int16), horizontal only (#677, #695); empty where none published. `Grid::watchOf`/`flux` (fluidkernel.h):
  kernel-side per-watched-block accumulation behind `Fluid::FlowAt` (#3650; FlowAt itself:
  `water.contract-gameplay-queries`). None is a per-cell velocity; the `--view-fall` bench camera (src/space/main.cpp,
  #540) shows falls.
- `Fluid::DrawnCurrentAt` (fluid.cpp) reads the LIVE `Brick::colFlow`, not the published copy: a sleeping brick's
  `colFlow` is zeroed at once, but the last published flow is drawn until `publishBrick`'s `flowRedraw` gate
  (cooldown plus magnitude-diff threshold - values in `publishBrick`) allows a republish, so a test reading it after
  sleep sees the zero while the screen lags (hook: `water.gotcha-lockstep-parity-flake`). A brick counts as moving
  for `kFilmHoldSteps` after its last motion (`water.water-mesh`); `RAYLIBGAME_FILM_HOLD=0` disables the hold;
  `Brick::moving` only decides the drawn current (`water.contract-film-draw`).
- `CpuTick` never steps springs: `StepSpring` (fluid.cpp) runs only inside `RunJob`'s step loop, which accumulates
  `stepAcc += kSubsteps * (kTickSeconds / 0.05)` (spring rates assume that cadence), then scales the step count by
  speed and `gTickMul`. A custom runner calling `CpuTick` directly must replicate that loop or springs never fire;
  injection shows in `GetLedger().spring`.
- `LedgerCause` (fluid.cpp: poured, taken, takenFree, spring, dried, displaced) has NO sink-removal cause: sink
  intake is counted host-side (`Site::Release::sinkUnits`, buffer `sinkOut`; `water.river-release`), never in the
  ledger. Derive it: sinkOut(t) = springAdd(t) - (volume(t) - volume(t-1)); validate end == start + springRun - sinkRun.
