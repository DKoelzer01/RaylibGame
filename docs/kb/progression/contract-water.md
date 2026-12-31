---
id: progression.contract-water
title: "Where the factory meets water: tanks, pumps, pipes, wheels"
kind: contract
area: progression
areas: [progression, water]
topics: [water, pipes, fluids, factory]
sources: [src/space/waterworks.cpp:Waterworks_Update, src/space/waterworks.h:kWaterPerUnit, src/engine/factorywater.h:Take, src/engine/factory.h:AddWater, src/engine/factory.h:PumpWater, src/engine/factory.h:TankRoom, src/engine/rotationsources.h:kWheelDipArea, src/space/alchemy.cpp:Alchemy_PlanRun, src/space/alchemy.cpp:Alchemy_Update, docs/kb/water/contract-gameplay-queries.md, "decisions.md recorded 2026-11-27", src/engine/fluid.h:FlowAt, "#3004", "src/space/waterworks.cpp:Waterworks_ScanStats", "#3564", src/engine/rotationsources.cpp:Sample, src/engine/s0world.cpp:Query, "#5989"]
paths: [src/engine/factory.cpp, src/engine/factorywater.cpp, src/engine/factorywater.h, src/space/waterworks.cpp, src/space/waterworks.h, src/engine/rotationsources.cpp, src/space/alchemy.cpp, src/engine/fluid.h, src/engine/s0world.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 37dbf6d2 kb-factcheck-progression1-3893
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
- One `Fluid::Take` 0.7 m under the pump (2.5 m reach), default kind (water), in whole fill units (15625/255 ml). Only the
  **returned** volume is used. A hand pump's goes straight into the network's tank. A powered pump keeps it until it has a
  whole unit (#6371: `Factory::PumpHeld`, 1/255 ml, saved with the machine as `ph`; asked only for the rest; "no water"
  while part of one is held and its last ask found none, never over "no power"; a removed pump's is gone, counted in `Factory::PumpHeldRemoved`), then `Factory::PumpDrain`
  takes the unit from its outputs and the 500 L enter the tank; alone before tanks it waits for 500 L of room. From the
  network's tank (`PipeTankNet_RunPass`): `Factory::AddWater` gets whole litres, each outlet a `Fluid::Pour` of whole
  units, the sub-litre rest stays in the tank (not saved).
- **Version-gated scan, instrumented (#3564):** `Waterworks_Update` (`src/space/waterworks.cpp`) is called every sim step (`src/space/main.cpp`) and returns until its internal accumulator reaches 0.5 s. Each plot's part scan and pump routes are cached and rebuilt only when its `version` changed; every pass still handles each cached route (tank room, pumping). The networks are built only for a plot with a pump. Each plot's pass is wrapped in a profile zone named "waterworks scan", and `Waterworks_ScanStats().waterworksPartsScanned` (`src/space/waterworks.h`) counts every part a rebuild looks at; it only grows and the reader zeroes it (main thread).

**S0 adapter (#5768).** The intake, the outlets and the water bucket ask `src/engine/factorywater.h:Take` / `Pour` /
`Scoop` / `Tip` (integer um = 1 ml) first; `kNotS0` means the old water decides and `Fluid::` is called as above. The S0 side is
`s0spot::Take` / `Pour`. S0 intake is credited to the network's tank in ml; what an S0 outlet has no room for goes back
into the tank, and that network's next intake is that much smaller. A bucket scoops or pours a whole m^3, else
nothing; a scoop checks the water in reach before it takes any.

**One tank per network (#3682), partly wired.** The game uses `pipetanknet` for membership (`PipeTankNet_BuildCells`) and
for each pass's exchange (`PipeTankNet_RunPass`; pumps on one network share the tank; cell capacity does not limit a pass).
Not wired: stored contents and their save lines, bucket exchange with a pipe. The tanks hold only water; essence shares the
pipe parts, so mixing is refused at placement (`Alchemy_PlaceRefusal`, `alchemy.cpp`).

**Units.** Factory tanks: litres (`kWaterTank` 4000, `kBucketLitres` 1000, both in `factory.cpp`). Fluid calls: m^3,
body-local positions.

**Water wheels** (`src/engine/rotationsources.cpp:Sample`, every 0.5 s): `s0world::Query` is asked first and its
body-local velocity (m/s) used; only where it returns false, `Fluid::FlowAt(body, at, 1.0)` (m^3/s) divided by
`kWheelDipArea` (0.75 m^2) where water is simulated, else `RiverCurrent`. S0 velocity is zero unless the dip point is
under S0's surface and not below its bed, so a wheel on a bank or above the S0 level reads 0 RPM (`RiverCurrent`'s
generated speed does not look at height). Far wheels take `LowestRpm` on S0 water as on simulated water. The sim gets
integers through `Factory::SetSourceRpm`: the RPM and, under S0, the wheel's capacity from water power
(`WheelPowerSu`, 450 SU per m^4/s x flow x head, head at most 1.5 m, #6008); the net counts that or 16 SU per RPM,
whichever is more (`Rotation::Node::leastSu`). The plain CPU fluid tick (also headless) reads flow watches (#3650); only
the persistent-slot tick (`RAYLIBGAME_CPU_SLOTS`, off by default) keeps no readout, so `FlowAt` stays 0 there.
Test: `factory/wheel-s0` (an `s0spot` box, not the S0 window).

**Essence** shares `Pipe` and `Outlet` but moves no fluid: a run with a water pump of any type (`IsWaterPump`:
`WaterPump`, `HandPump`, `RotaryPump`; #3004) is refused (`Alchemy_PlanRun`), and a spill only makes sparks and a hiss
(no `Fluid::Pour` yet; `Alchemy_EssenceKind` is reserved).

**Steam in pipes** (#5966, `BuildSteamNets` in `factory.cpp`): the factory reuses the same pipe cells. A face-joined set
touching a water pump, outlet, essence vessel, mana mixer, infusion coil or fluid input hatch carries no steam. Steam
is not stored or saved. The only consumer is the `SteamUser` interface (`SteamNetFor`); no part in the game makes one yet, and engines draw by contact.

**Promises.** Progression: main thread only, `Take`'s return value, integers to the sim. Water: `Take` returns what
will be taken; a `Pour` is queued for a later step (`water.contract-gameplay-queries`).

**Settled 2026-12-04 (Progression review).**
- `FlowAt` returns a discharge in **m^3/s** (`src/engine/fluid.h`, comment on `FlowAt`; `fluid/flow-meter` reads ~1 m^3/s).
  `rotationsources.cpp` is right to divide by the dipped area to get m/s.

**Pipe tanks are not saved.** `netTanks` in `src/space/waterworks.cpp` (per-network tank kept between passes, normally under a litre per sink tank) is runtime state only: `Waterworks_ResetFlow` clears it and no save writes it, so its water is lost on save/load. Where a refused outlet pour is kept in the pipe (#6185), up to one pass's pour per network can also be held and lost.

**Far pump takes are booked, not created.** A pump intake far from any S0 window goes through `factorywater::Take` to `s0world::World::Take` (`src/engine/s0world.cpp`); `World::BookTake` clamps the take to `World::FarThere` — the water of the covering built or saved region (generated water only where none covers the point) plus `BookedNear`, 0 while the region is unreadable or not ready — and records `book.add(netId, local, -got)` in the `EarlyBook`, so the full amount is booked against that water. Offline only, in a built region `FarOwner`/`FarAsk` with `ServeFar` draws real site water and books only the shortfall; in multiplayer `FarOwner` returns nullptr for any non-offline net role, so such takes are booked in full through `BookTake` even in a built region.
