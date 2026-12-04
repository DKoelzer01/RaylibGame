---
id: progression.contract-water
title: Where the factory meets water: tanks, pumps, pipes, wheels
kind: contract
area: progression
areas: [progression, water]
topics: [water, pipes, fluids, factory]
sources: [src/space/waterworks.cpp:Waterworks_Update, src/space/waterworks.h:kWaterPerUnit, src/engine/factory.h:AddWater, src/engine/factory.h:PumpWater, src/engine/factory.h:TankRoom, src/engine/rotationsources.h:kWheelDipArea, src/space/alchemy.cpp:Alchemy_PlanRun, src/space/alchemy.cpp:Alchemy_Update, docs/kb/water/contract-gameplay-queries.md, "decisions.md recorded 2026-11-27"]
paths: [src/engine/factory.cpp, src/space/waterworks.cpp, src/space/waterworks.h, src/engine/rotationsources.cpp, src/space/alchemy.cpp, src/engine/fluid.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 fa7f157d progression-verify
status: draft
---
Water in the world (cells, kinds, flow) is Water's (`water.overview`, `water.contract-gameplay-queries`). Water inside
a machine is an integer in the factory. Everything below runs on the **main thread**; the sim thread never touches
fluid cells.

**Pumps and pipes** (`src/space/waterworks.cpp:Waterworks_Update`, called from the game loop, one pass every 0.5 s):
- Per `WaterPump`, `HandPump` or `RotaryPump`: flood-fill `Pipe` cells face to face from the pump, collecting `Outlet`
  parts and machines with `Factory::TakesWater` (boilers, fluid input hatches).
- Amount: `Factory::PumpWater` units x `kWaterPerUnit` (0.5 m^3 a unit); a hand pump gives `kHandPumpRate` 0.05 m^3/s.
  Tanks only: capped by their room (`Factory::TankRoom`, litres; under 100 L of room is ignored).
- One `Fluid::Take(body, intake, want m^3, 2.5 m)` 0.7 m under the pump, default kind (water). Only the **returned**
  volume is used: `Factory::Drain` removes that many "water" units from the pump, `Factory::AddWater` gets litres
  (m^3 x 1000), and each outlet gets an equal `Fluid::Pour` (m^3).

**Units.** Factory tanks: litres (`kWaterTank` 4000, `kBucketLitres` 1000, both in `factory.cpp`). Fluid calls: m^3,
body-local positions.

**Water wheels** (`src/engine/rotationsources.*`, sampled every 0.5 s): `RiverCurrent` for generated rivers,
`Fluid::FlowAt(body, at, 1.0)` divided by `kWheelDipArea` (0.75 m^2) where water is simulated; the sim gets an integer
through `Factory::SetSourceRpm`. `FlowAt` is 0 in CPU fluid mode (headless server): wheels on simulated water stand
still there.

**Essence** shares `Pipe` and `Outlet` but makes no fluid call: a run with a `WaterPump` or `HandPump` is refused
(`Alchemy_PlanRun`), and a spill only makes sparks (no `Fluid::Pour` yet; `Alchemy_EssenceKind` is reserved).

**Promises.** Progression: main thread only, `Take`'s return value, integers to the sim. Water: `Take` returns what
will be taken; a `Pour` appears at the next step.

**Disagreements.** Water's card gives `FlowAt` in m/s; `rotationsources.h` treats it as m^3/s. `Alchemy_Update` does
not list `RotaryPump`, so a rotary pump on an essence run is not refused (unverified in play).
