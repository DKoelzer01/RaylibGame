---
id: progression.gotcha-stale-header-comments
title: File-top comments that describe an older factory
kind: gotcha
area: progression
topics: [docs, factory, research]
sources: [src/engine/factory.h, src/engine/beltsim.h, src/engine/multiblock.h, src/engine/conduit.h, src/engine/conduitnet.h, src/space/research.h, src/space/researchtab.h, resources/data/research.txt, resources/data/tome.txt, tests/scenarios/research_labs.cpp, src/engine/factory.cpp:StepBelts, src/engine/factory.cpp:LoadMachineDefs]
paths: [src/engine/factory.h, src/engine/beltsim.h, src/engine/multiblock.h, src/engine/conduit.h, src/engine/conduitnet.h, src/space/research.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 fa7f157d progression-verify
status: draft
---
**Trap.** These comments are wrong on staging; a spec written from them is wrong.

- "No game code calls it yet": `src/engine/beltsim.h` (called by `StepBelts`), `multiblock.h` (`factory.cpp` calls `Multiblock_Members`,
  `src/space/buildtool.cpp`), `conduit.h` (`LoadMachineDefs` calls `Conduit_ParsePorts`), `conduitnet.h`
  (`factory.cpp` calls `Conduit_BuildGraph` and `Conduit_MaxFlow` for power).
- "Nothing is gated by research yet": `src/space/research.h`, `researchtab.h`, `resources/data/research.txt`,
  `tome.txt`, `tests/scenarios/research_labs.cpp`. The gate exists (`src/space/researchgate.h`).
- `src/engine/factory.h` top: five machine kinds, conveyor cells, far plots at one 20x step a second. That is only the
  measuring minute (`progression.plot-modes-summary`).
- `factory.h` at `SetMode`: "a disassembling assembler idles". Disassembly works.
- `machines.txt` keeps `forge_hammer`, `alloy_smelter`, `steam_macerator`: no recipes, removed on load by the ladder
  migration.

**What to do.** Trust function bodies and tests; check "unused" with `code_refs`.
