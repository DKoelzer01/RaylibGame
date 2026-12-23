---
id: progression.overview
title: Progression on one page (factory sim, ladder, research, magic crafting)
kind: overview
area: progression
topics: [factory, ladder, research, magic, belts, machines]
sources: [src/engine/factory.h, src/engine/factory.cpp:SimLoop, src/engine/plots.h:PartType, src/space/researchgate.h, src/space/alchemy.h, docs/kb/INDEX.md, "#997", "#1271", "#1030", "#1001"]
paths: [src/engine/factory.h, src/engine/factory.cpp, src/space/research.h, src/space/researchgate.h, src/space/alchemy.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 591525d9 kbp2-g4
status: reviewed
---
**What the area is.** Everything that turns placed machine parts into production and gates it: the factory simulation, its
machines, power, belts, rotation and multiblocks; the tier ladder and research; and the crafting side of magic (siphons,
alchemy, transmutation). Spells, rituals and the Tome UI belong to UI/UX and Adventure; pipes carrying water belong to Water.

**The parts and where they live.**
- **Factory sim** (`src/engine/factory.cpp`, API `namespace Factory` in `factory.h`): its own thread, 20 ticks per second
  (`kTicksPerSecond`), integer machine state, one `PlotSim` per plot. See `progression.factory-thread-and-tick`,
  `progression.machine-step`, `progression.power-nets`, `progression.plot-modes-summary`.
- **Item transport**: old cell conveyors (item nets) and thin belts (`beltsim.*`, `beltsync.*`, `belttool.*`). See
  `progression.item-nets-and-belts`.
- **Rotation** (`rotation.*`, `rotationparts.*`, `rotationplot.*`, `rotationsources.*`): shafts, cogs, cranks, wheels;
  integer milli-RPM. See `progression.rotation`.
- **Conduits** (`conduit.*`, `conduitnet.*`): cables, pipes and belts as runs on a 1/8-cell sub-grid; integer max-flow.
- **Multiblocks** (`multiblock.*`): formed structures run as one factory machine. See `progression.multiblocks`.
- **Tiers** (`machinetiers.*`, `disassembly.*`): LV/MV/HV variants, overclock, disassembly yields.
- **Drills, deposits, ruin cache locks** (`deposits.*`, `caches.*`). See `progression.drills-deposits-caches`.
- **Ladder and research** (`src/space/research.*`, `researchgate.*`, `researchlabs.cpp`, `laddertasks.cpp`,
  `laddermigrate.*`, `recipebook.*`). See `progression.research-and-gate`, `progression.ladder-and-migration`.
- **Magic crafting** (`magicmachines.*`, `alchemy.*`, `mana.*`, `transmute.*`), behind `RAYLIBGAME_MAGIC` (on by default). See
  `progression.alchemy-essence`, `progression.magic-machines-mana`.

**Entry points.** The main thread calls `Factory::Sync(Scene&)` every frame (sends changed plot layouts, delivers results)
and `Factory::Advance(simDt)` (grants ticks). The UI acts on machines through `src/space/machineact.h` (direct in single
player, a `MachineAction` request to the server when joined). The sim publishes `MachineView` and statistics for the UI.

**Threads.** Main thread: layouts and commands in, views out; calls that reach sim state directly (`Factory::SetVariant`,
`SetAlt`, `SkipTicks`, `Save`) take `simMutex`. Factory thread: `SimLoop`; big ticks spread plots over up to 4
threads, the factory thread included (`kMaxWorkers`). Main locks: `simMutex`, `queueMutex`, `viewMutex`. A joined client runs no ticks (`Factory::SetRemote`).

**Data files** (`resources/data/`): `machines.txt`, `machine_recipes.txt`, `recipes.txt`, `items.txt`, `machine_tiers.txt`,
`multiblocks.txt`, `conduits.txt`, `tiers.txt`, `research.txt`, `recipe_unlocks.txt`. See `progression.filemap-data`.

**Why it is built this way.** Factories must stay cheap at thousands of machines and identical on host and client, so the
sim is integer, per plot, in a fixed order, and far plots run from measured rates.

**Do not.** Do not read or write sim state from the main thread without `simMutex`, add floats to the integer-only files
(`progression.invariant-integer-sim-files`), or insert a part type mid-enum (`progression.invariant-part-types-append`).
