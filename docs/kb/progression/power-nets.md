---
id: progression.power-nets
title: Power nets (EU, voltage tiers, cable capacity, batteries)
kind: subsystem
area: progression
topics: [factory, power, cables]
sources: [src/engine/factory.cpp:TickPlot, src/engine/conduitnet.h:Conduit_MaxFlow, src/engine/factory.cpp:LoadMachineDefs, resources/data/machines.txt, resources/data/conduits.txt, "#1266", "#1620", "#3483"]
paths: [src/engine/factory.cpp, src/engine/conduitnet.cpp, resources/data/machines.txt, resources/data/conduits.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b5be3c6c Progression
status: reviewed
---
Power is EU per tick on a net of cables inside one plot. Each tick, in `TickPlot` after rotation:
generators burn fuel into EU at their voltage, batteries give or take, consumers ask for their recipe's EU per tick.

- **Voltage:** a machine refuses a net above its own voltage: status `Overvoltage` (`VoltsOf(m) < net.voltage`). Tiers:
  LV 32 V, MV 128 V, HV 512 V (`machine_tiers.txt`; the file also lists EV 2048 and IV 8192).
- **Cable capacity:** what a cable run carries is solved by an integer max-flow (`Conduit_MaxFlow`,
  `src/engine/conduitnet.cpp`); `conduits.txt` gives `cable copper | item cable | units 8 | volts 32`. Parallel cables carry more
  (`Factory.ACableCarriesItsCapacity`, `Factory.ParallelCablesCarryMore`).
- **Shortfall:** when the cables cannot carry the demand, every consumer gets the largest equal share (in 1/1024 steps)
  the cables deliver; when supply is short, each gets `need * available / demand`. Machines slow down; they must not stall
  (`Factory.AnOverloadedPowerNetSlowsItsMachinesNearThePlayerAndDoesNotStallThem`, see
  `progression.gotcha-overloaded-net-rounding`).
- **Battery:** `kBatteryCapacity` 100000 EU, `kBatteryRate` 64 EU per tick.
- A machine with full outputs draws nothing (`Factory.AMachineWithFullOutputsDrawsNoPower`).
- **`received` lifecycle (#3483):** `Machine::received` (EU this tick) is re-zeroed each tick only for machines that are
  members of a power net (`TickPlot`'s power-net loop), and for every machine on a layout rebuild (`BuildNets`, which also
  resets `itemNet`/`powerNet`). A machine cut off from its cables therefore draws nothing: `MbTakePower` hands an energy
  hatch's `received` to its controller, and a stale value would keep powering the multiblock
  (`Factory.AnEnergyHatchCutFromItsCablesStopsTheStructureItFed`).
- **Work rate (#1356):** `JobEu(m)` (factory.cpp) is the EU per tick the current job needs: an energy hatch's demand, a
  disassembly's or the running recipe's EU, -1 for an `MbController` or when nothing draws. A working EU machine with
  `received < JobEu` publishes `received * 100 / JobEu` percent, which the main thread reads with `Factory::WorkRate`;
  never read `PlotSim` from the main thread.
- Steam: a boiler makes steam (EU per tick at full heat, `kHeatMax` 400 ticks to heat) for engines touching it; a dynamo
  turns rotation into EU, a motor EU into rotation (`machines.txt` power words `steam`, `engine`, `dynamo`, `motor`).

**Why.** Voltage tiers gate machines by tier; the capacity solve makes cable size matter.

**Do not** compute shares in floating point or per-tick rounding without a carry: see the gotcha above.
