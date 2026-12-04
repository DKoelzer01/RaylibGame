---
id: progression.machine-step
title: How a machine picks a recipe, progresses and finishes
kind: subsystem
area: progression
topics: [factory, machines, recipes]
sources: [src/engine/factory.cpp:TickPlot, src/engine/factory.h:MachineStatus, src/engine/factory.h:MachineView, src/engine/machinetiers.h:MachineTiers_Steps, "#193", "#1266", "#1214"]
paths: [src/engine/factory.cpp, src/engine/factory.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 fa7f157d progression-verify
status: draft
---
Inside `TickPlot` (`src/engine/factory.cpp`), each awake machine:

1. **Chooses a recipe** when idle: the chosen alternate (`Factory::SetAlt`) first, then by its input slots left to right,
   then file order of `machine_recipes.txt`. A recipe is usable only if the machine type, alternate, variant
   (`SetVariant`), pick (`SetPick`) and tier match (`MachineTiers_Steps >= 0`), the inputs are present, and its output is
   not research-locked (`Factory::SetLockedOutputs`).
2. **Progresses** by its power kind: EU from its net (a fractional share carried in `euCarry`), fuel burn (bellows speed
   it), rotation (permille of speed accumulated in `rotAcc`), manual strikes (`Factory::Strike`), or by itself.
3. **Finishes** only when every output fits; otherwise the status is `OutputFull` and it draws no power. Inputs are
   checked at the start and **consumed at the finish**; if they are removed mid-craft the craft is cancelled
   (#193 (consume inputs when a craft finishes)). Chance outputs ("0.25%") are paid exactly through a per-machine carry
   (`chanceCarry`), not by random numbers.

**Status** (`Factory::MachineStatus`): Idle, Working, NoPower, Overvoltage, OutputFull, NoFuel, NoLoad, NoWater,
NoDeposit, Depleted, TooClose. Statistics count 8 buckets; drill waits count as idle.

**Sleep.** A machine with nothing to do sleeps and is woken by inserts, layout changes and its nets (#1214 (sleeping
machines and conveyor networks)). Sleeping must change nothing but time
(`Factory.SleepingMachinesAndNetworksChangeNothingButTheTime`).

**Limits.** 4 stacks per side (`kSlots`), a chest has `Inventory::kGrid` slots, water tank `kWaterTank` 4000 L.

**Do not** consume inputs at the start of a craft, or roll chance outputs with a random generator: both break the
host/client hash and the summary's "never more" rule.
