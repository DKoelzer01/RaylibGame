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
verified: 2026-12-22 591525d9 kbp2-g1
status: reviewed
---
**Trap.** These comments are wrong on staging; a spec written from them is wrong.

- "No game code calls it yet": `src/engine/beltsim.h` (called by `StepBelts`), `multiblock.h` (`factory.cpp` calls `Multiblock_Members`,
  `src/space/buildtool.cpp`), `conduit.h` (`LoadMachineDefs` calls `Conduit_ParsePorts`), `conduitnet.h`
  (`factory.cpp` calls `Conduit_BuildGraph` and `Conduit_MaxFlow` for power).
- `conduit.h` at `ConduitKind`: "Tube (#3811): parse and save only". Tube runs are placed, simulated as belt lines and
  sent in the belt snapshot (`progression.subsystem-tube-mode`).
- "Nothing is gated by research yet": `src/space/research.h`, `researchtab.h`, `resources/data/research.txt`,
  `tome.txt`, `tests/scenarios/research_labs.cpp`. The gate exists (`src/space/researchgate.h`).
- `src/engine/factory.h` top: five machine kinds, conveyor cells, far plots at one 20x step a second. By default that is only
  the measuring minute (`progression.plot-modes-summary`); `RAYLIBGAME_FACTORY_SUMMARY=0` keeps the 20-tick step.
- `src/engine/plots.h`: `ManaMixer, InfusionCoil` "on LV" (they are MV, 128 V in `machines.txt`); a part type "may be
  added anywhere" (true for saves only, `progression.invariant-part-types-append`).
- `factory.h` at `SetMode`: "a disassembling assembler idles". Disassembly works.
- `machines.txt` keeps `forge_hammer`, `alloy_smelter`, `steam_macerator`: no recipes; loading a pre-ladder save turns
  placed ones into chests (`LadderMigrate_World`).

**What to do.** Trust function bodies and tests; check "unused" with `code_refs`.
