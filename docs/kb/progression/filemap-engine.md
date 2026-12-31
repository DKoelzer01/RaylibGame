---
id: progression.filemap-engine
title: Which engine files hold the factory
kind: filemap
area: progression
topics: [factory, files]
sources: [src/engine/factory.h, src/engine/beltsim.h, src/engine/conduit.h, src/engine/rotation.h, src/engine/multiblock.h, src/engine/machinetiers.h, tools/ci/sim_integer_files.txt]
paths: [src/engine/factory.cpp, src/engine/plots.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 591525d98 kb-factcheck-3893
status: reviewed
---
All under `src/engine/` (the static engine library). `(int)` = on the integer-only list.

| file | holds |
|---|---|
| `factory.h` | the whole public API (`namespace Factory`), `MachineView`, `MachineStatus`, hooks `gFactoryExtraRecipes`, `gFactoryDeliver`, `gFactoryMade` |
| `factory.cpp` | everything else: data loading, `SimLoop`, `TickPlot`, power, machines, item nets, `StepBelts`, multiblock jobs (`Mb*`), summary sim, statistics, `Save`/`Load`, `StateHash`, and the `TEST(Factory, ...)` unit tests. About 9500 lines: give a function name when you point at it |
| `beltsim.*` (int) | thin belt lines: `Belt_Step`, `Belt_TryInsert`, `Belt_Checksum` |
| `beltsync.*` | belt replication: `BeltReplica`, `BeltClient`, `Belt_PlotChecksum` |
| `conduit.*` (int) | runs on the 1/8-cell sub-grid: validation, occupancy, `Conduit_CheckPlace`, ports, save text |
| `conduitnet.*` (int) | run graph and integer max-flow |
| `rotation.*` (int) | the rotation solver and its constants |
| `rotationparts.*` (int) | per-part rotation specs |
| `rotationplot.*` (int) | plot parts to solver nodes, one `RotationPlot` per plot |
| `rotationsources.*` | water wheel and windmill speeds from the world (floats allowed here) |
| `multiblock.*` | structure definitions, validation, forming |
| `machinetiers.*` | voltage tiers, variants, overclock, yields |
| `disassembly.*` | what an item gives back |
| `deposits.*` | drill pools and grades |
| `caches.*`, `cacheopeners.*` | ruin cache reward roll and openers |
| `components.*` | the cost model for components (`Components_Cost`) |
| `saveversion.h`, `savemigrate.*` | `kSaveVersion` (17) and the save migration steps |
| `forms.*` | component shapes to recipes |
| `plots.h`, `plots.cpp` | `PartType`, `IsMachine`, `PartMachineName`, the part name palette, `Plot::belts` |
| `inventory.*` | `Inventory`, `kGrid` |

Unit tests live at the bottom of each `.cpp` under `#ifdef RAYLIBGAME_UNIT_TESTS`.
The comments at the top of `factory.h`, `beltsim.h`, `multiblock.h`, `conduit.h` and `conduitnet.h` are out of date
(`progression.gotcha-stale-header-comments`).
