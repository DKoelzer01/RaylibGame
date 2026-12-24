---
id: progression.invariant-belt-single-file
title: "A belt line is one file of items: the belt sim never reads run.size"
kind: invariant
area: progression
topics: [belts, conduits, nets]
sources: [src/engine/beltsim.h:kBeltGap, src/engine/beltsim.cpp:Belt_MakeLine, src/engine/factory.cpp:BuildBelts, src/engine/conduit.h:ConduitRun, src/engine/conduit.cpp:Conduit_ValidRun]
paths: [src/engine/beltsim.h, src/engine/beltsim.cpp, src/engine/conduit.cpp, src/engine/factory.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 591525d9 kbp2-g1
status: draft
---
A belt run becomes one 1-D line in the belt sim: `Belt_MakeLine` (`src/engine/beltsim.cpp`) sets the length from
`Conduit_Length` and never reads `ConduitRun::size` (`src/engine/conduit.h`). Items travel in a single file, each at
least `kBeltGap` behind the one ahead (`src/engine/beltsim.h`), and each moves at most the line's speed per tick, so
throughput comes from the material speed only: `BuildBelts` (`src/engine/factory.cpp`) passes the catalog material's
speed and density is fixed by `kBeltGap`. A belt's size is pinned to `kBeltWidth` by
`Conduit_ValidRun`, and its placed blocks and cost do not read `run.size` either (`AddRunBlock` uses `AddBeltBlock`;
`Conduit_Cost` charges a belt by length). A tube run is also in `Plot::belts` and its blocks use `size`, but it
costs 1 tube item a cell of length like a belt (#1695). See progression.subsystem-beltsim-axis and progression.item-nets-and-belts.
