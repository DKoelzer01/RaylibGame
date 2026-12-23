---
id: progression.contract-water
title: "Where the factory meets water: tanks, pumps, pipes, wheels"
kind: contract
area: progression
areas: [progression, water]
topics: [water, pipes, fluids, factory]
sources: [src/space/waterworks.cpp:Waterworks_Update, src/space/waterworks.h:kWaterPerUnit, src/engine/factory.h:AddWater, src/engine/factory.h:PumpWater, src/engine/factory.h:TankRoom, src/engine/rotationsources.h:kWheelDipArea, src/space/alchemy.cpp:Alchemy_PlanRun, src/space/alchemy.cpp:Alchemy_Update, docs/kb/water/contract-gameplay-queries.md, "decisions.md recorded 2026-11-27", src/engine/fluid.h:FlowAt, "#3004", "src/space/waterworks.cpp:Waterworks_ScanStats", "#3564"]
paths: [src/engine/factory.cpp, src/space/waterworks.cpp, src/space/waterworks.h, src/engine/rotationsources.cpp, src/space/alchemy.cpp, src/engine/fluid.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 ce0e85ca kb-batch-11
status: reviewed
---
Water in the world (cells, kinds, flow) is Water's (`water.overview`, `water.contract-gameplay-queries`). Water inside
a machine is an integer in the factory. Everything below runs on the **main thread**; the sim thread never touches
fluid cells.

**Pumps and pipes** (`src/space/waterworks.cpp:Waterworks_Update`, called from the game loop, one pass every 0.5 s):
- Per `WaterPump`, `HandPump` or `RotaryPump`: the pipe networks its cells touch (`PipeTankNet_BuildCells`, face-joined `Pipe`
  cells, no size cap; #3682) give it their `Outlet` parts and machines with `Factory::TakesWater` (boilers, fluid input
  hatches), plus those against the pump itself; each once, in part-index order, cached per plot version.
- Amount: `Factory::PumpWater` units x `kWaterPerUnit` (0.5 m^3 a unit); a hand pump gives `kHandPumpRate` 0.05 m^3/s.
  Tanks only: capped by their room (`Factory::TankRoom`, litres; under 100 L of room is ignored).
- One `Fluid::Take(body, intake, want m^3, 2.5 m)` 0.7 m under the pump, default kind (water). Only the **returned**
  volume is used: `Factory::Drain` removes that many "water" units from the pump, `Factory::AddWater` gets litres
  (m^3 x 1000), and each outlet gets an equal `Fluid::Pour` (m^3).
- **The scan runs before the pump check:** the per-part loop (`Plot::Footprint` plus a cell-map insert for every `Pipe`/`Outlet` part, `Factory::TakesWater` for every other part) runs for every plot of every planetoid, pumps or not; the networks are built only for a plot with a pump.
- **No version gate, and instrumented (#3564):** `Waterworks_Update` (`src/space/waterworks.cpp`) is called every sim step (`src/space/main.cpp`) and returns until its internal accumulator reaches 0.5 s. Unlike `RotationSources_Update` (rebuilds a plot only when its `version` changed) and `Factory::Sync` (resends a plot's layout only when its `version` or formed hash changed), every pass re-scans every plot of every planetoid even when nothing changed. Each plot's scan is wrapped in a profile zone named "waterworks scan", and `Waterworks_ScanStats().waterworksPartsScanned` (`src/space/waterworks.h`) counts every part the scan looks at; it only grows and the reader zeroes it (main thread).

**One-tank primitives (#3682) are not wired in.** `src/engine/pipetank.h` (integer ml `PipeTank`, pump, scoop, pour,
ledger) is used by `pipetanknet.cpp`; the game calls `pipetanknet` only for network membership (`PipeTankNet_BuildCells`,
`PipeTankNet_CellKey`). No pipe network holds an amount yet.

**Units.** Factory tanks: litres (`kWaterTank` 4000, `kBucketLitres` 1000, both in `factory.cpp`). Fluid calls: m^3,
body-local positions.

**Water wheels** (`src/engine/rotationsources.*`, sampled every 0.5 s): `RiverCurrent` for generated rivers,
`Fluid::FlowAt(body, at, 1.0)` (m^3/s) divided by `kWheelDipArea` (0.75 m^2) where water is simulated; the sim gets an integer
through `Factory::SetSourceRpm`. `FlowAt` is 0 in CPU fluid mode (headless server): wheels on simulated water stand
still there.

**Essence** shares `Pipe` and `Outlet` but makes no fluid call: a run with a `WaterPump` or `HandPump` is refused
(`Alchemy_PlanRun`), and a spill only makes sparks (no `Fluid::Pour` yet; `Alchemy_EssenceKind` is reserved).

**Promises.** Progression: main thread only, `Take`'s return value, integers to the sim. Water: `Take` returns what
will be taken; a `Pour` appears at the next step.

**Settled 2026-12-04 (Progression review).**
- `FlowAt` returns a discharge in **m^3/s** (`src/engine/fluid.h`, comment on `FlowAt`; `fluid/flow-meter` reads ~1 m^3/s).
  `rotationsources.cpp` is right to divide by the dipped area to get m/s. `water.contract-gameplay-queries` says m/s: wrong there.
- A `RotaryPump` on an essence run is **not** refused: `Alchemy_Update` collects only `WaterPump` and `HandPump` as run
  ends, while `Waterworks_Update` pumps water down the same pipes. Bug #3004 (rotary pump on an essence run not refused).
