---
id: progression.test-map-unit-engine-suites
title: Unit test suites for belts, conduits, rotation, multiblocks, tiers, drills, caches
kind: test-map
area: progression
topics: [tests, unit, belts, rotation, multiblocks, conduits]
sources: [src/engine/multiblock.cpp, src/engine/conduit.cpp, src/engine/conduitnet.cpp, src/engine/rotation.cpp, src/engine/rotationparts.cpp, src/engine/rotationplot.cpp, src/engine/rotationsources.cpp, src/engine/beltsim.cpp, src/engine/beltsync.cpp, src/engine/disassembly.cpp, src/engine/caches.cpp, src/engine/cacheopeners.cpp, src/engine/machinetiers.cpp, src/engine/deposits.cpp, src/engine/plots.cpp]
paths: [src/engine/multiblock.cpp, src/engine/conduit.cpp, src/engine/conduitnet.cpp, src/engine/rotation.cpp, src/engine/beltsim.cpp, src/engine/beltsync.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dbbcdab67 kbp3-g2
status: draft
---
Suite names and counts are exact; "pins" is read from test names, bodies not read. Run one
suite in the sandbox: `tools/sandbox.sh '$TESTS --gtest_filter=BeltSim.*'`.

| suite (tests) | file in `src/engine/` | pins |
|---|---|---|
| `BeltSim` (10) | `beltsim.cpp` | gap encoding against a position reference, throughput, merge yield; `FixedRunMatchesTheGoldenHash` and `Deterministic` are **bit-exact** |
| `Belt` (2) | `beltsim.cpp` | `StepMatchesPinnedFixture` pins a checksum (**bit-exact**); a step with every line asleep changes nothing |
| `BeltSync` (5) | `beltsync.cpp` | `AReplicaReplaysTheServerExactly` (**bit-exact**); drift, a gap or a new layout asks for a snapshot |
| `Conduit` (30) | `conduit.cpp` | run validity, slots, cost, ports (`BeltPorts`, `PipePorts`, `CellPorts`), save and load |
| `ConduitNet` (12) | `conduitnet.cpp` | run graph (corners, T joints), `OrderIndependent`, integer max-flow |
| `Rotation` (15) | `rotation.cpp` | stress ratio, overload slowdown, gear ratios, jams, order independence |
| `RotationParts` (9) | `rotationparts.cpp` | shaft lines, cogs, gearboxes, machine ports |
| `RotationPlot` (7) | `rotationplot.cpp` | turned parts land on the asked cell; five millstones on one crank are too slow |
| `RotationSources` (4) | `rotationsources.cpp` | wheel follows the flow; windmill cut-in; a far wheel uses the last minute minimum |
| `Multiblock` (17), `MultiblockForming` (5), `MultiblockLooks` (1) | `multiblock.cpp` | parsing, ghost growth, hatches, shared walls, forming, `SavesAsPlots6AndOldSavesLoadUnformed` |
| `MachineTiers` (3) | `machinetiers.cpp` | overclock halves the time and quadruples EU per step; every variant has its own recipe |
| `Disassembly` (6) | `disassembly.cpp` | yields per tier gap, seeded chance rolls, `CraftThenScrapNeverGains` |
| `Deposits` (4) | `deposits.cpp` | deposits.txt parses; ids distinct per cell and never zero |
| `Caches` (6) | `caches.cpp` | reward roll is deterministic; rewards follow team progress |
| `CacheOpenersTest` (5) | `cacheopeners.cpp` | names not read `(asserts unverified)` |
| `PlotBelts` (3), `PartPalette` (1) | `plots.cpp` | names not read `(asserts unverified)` |

A second `Caches` suite (2 tests) is in `src/space/cacherewards.cpp`.
