---
id: progression.invariant-plot-regions-derived
title: "The sub-plot region index (PlotSim::regions) is derived data: no tick, hash, save or net code reads it"
kind: invariant
area: progression
topics: [determinism, factory, saves]
sources: [src/engine/factory.cpp:RebuildRegions, src/engine/plots.cpp:Plot_RegionOfCell, "#4876"]
paths: [src/engine/factory.cpp, src/engine/plots.cpp, src/engine/plots.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 eca2dbc9 coordinator-22
status: draft
---
`PlotSim::regions` maps a region (`kRegionSections` = 4 sections per axis, so 64 cells or 32 m; negative keys floor
downwards) to indices into `PlotSim::machines`. A machine is filed under the region of `cells[0]`. `RebuildRegions` fills
it after `ApplyLayout` replaces the machine list.

As of step 1 of #4876 it is read-only, derived data: `TickPlot`, `Factory::Sync`, `StateHash`, `Save` and the net code
must not read or hash it. On staging only `RebuildRegions` and tests touch it.

**Guard:** `Factory.RegionsNotHashedNorSaved` (the hash and the saved bytes stay the same with the index cleared and
rebuilt).

**If broken:** state that is in neither the hash nor the save would steer the sim or the wire, so a host, a client and a
reloaded world could differ with no hash mismatch to show it.

A later step of #4876 that makes regions a unit of apply, sim or net has to revisit this card. See
`progression.contract-layoutmsg-rebuild`.
