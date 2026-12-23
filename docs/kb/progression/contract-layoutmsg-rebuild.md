---
id: progression.contract-layoutmsg-rebuild
title: "The LayoutMsg rebuild contract in Factory::Sync: order, triggers, cacheable per-part state"
kind: contract
area: progression
topics: [factory, layout, determinism]
sources: [src/engine/factory.cpp:Factory::Sync, src/engine/factory.cpp:ApplyLayout, "#854", src/engine/factory.cpp:RebuildRegions, src/engine/plots.cpp:Plot_RegionOfCell]
paths: [src/engine/factory.cpp, src/engine/multiblock.cpp, src/space/hostserver.cpp, src/engine/plots.cpp, src/engine/rotationplot.cpp, src/engine/deposits.cpp, src/engine/voxel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 42c3d624 kb-review-set-D
status: draft
---
**The contract.** `Factory::Sync` (src/engine/factory.cpp, main thread) rebuilds a changed plot's whole `LayoutMsg` from its parts and pushes it on `layoutQueue`; the sim thread applies it with `ApplyLayout`. Three rules bound any incremental or cached rebuild.

**Order is load-bearing.** The part scan pushes into `LayoutMsg`'s parallel vectors (`machines`, `machineCells`, `machineVariant`, `machineTier`, `machineDrill`, `machineHatch`, `conveyors`, `cables`, `rotation`) in ascending part-index order, and `ApplyLayout` builds `ps.machines` in `L.machines` order. The anonymous per-plot `StateHash(ps)` mixes machines in `ps.machines` order, so a message with the same content in another order changes the state hash. An incremental rebuild must emit parts in ascending part index, as the full scan does (a `std::map` keyed by part index iterates in that order). See `progression.gotcha-statehash-coverage` and `progression.factory-thread-and-tick`.

**Derived per-machine indexes.** `ApplyLayout` replaces the list at `ps->machines = std::move(next)`; an index of machine
positions is rebuilt right after it (`RebuildRegions`; the same-layout early return keeps the old list). `PlotSim::regions`
maps a 4x4x4-section region (64 cells, 32 m; `Plot_RegionOfCell` of `cells[0]`) to machine indices. It is derived data: on
staging only `RebuildRegions` and tests touch it (#4876 step 1).

**Rebuild triggers beyond part edits.** `Factory::Sync` rebuilds when `sentLedger.NeedsSend` says so: the plot has no entry, or its recorded version or formed hash differs from `pl->version` or `formedHash` (an FNV-1a hash of `pl->formed`, computed in `Sync`). Paths that change a plot without a part edit:
- `Multiblock_SetFormed` (src/engine/multiblock.cpp; called by the host's Form op in src/space/hostserver.cpp and by the build tool and net client) edits `plot.formed` and bumps no version; the `formedHash` gate catches it.
- `refundTo` (#854): hostserver sets `plot->refundTo = session` just before `plot->removeBelt` (BeltRemove op) and, for a machine part, just before `plot->remove` (Remove op). `removeBelt` and `remove` both bump the version. `Sync` copies it into `L.refundTo` and zeroes `pl->refundTo`.
- Belt edits: `Plot::addRun` (and `addBelt` through it), `Plot::removeBelt` and `PlotSet::adopt` bump the version and touch no part.

So a cached rebuild must still re-run the structures loop (it reads `pl->formed`), the `refundTo` read and the `L.belts = pl->belts` copy on every rebuild; only per-part contributions are cacheable, never the whole message.

**What a per-part cache may rely on.** What the scan reads for one part is the part, static tables and the plot's fixed basis: `RotationPlot_Describe` (src/engine/rotationplot.cpp) reads `part.type`, `part.orient` and `Plot::Footprint`; a drill reads `Deposits_All` (src/engine/deposits.cpp, a function-local static), `OreFamilies_All`, `PlanetField::depositBelow` (src/engine/voxel.cpp, the static vein grid) and `Plot::toBody`. Key the cache per plot, and clear it in `Factory::Reset`, which clears `sentLedger` (not checked: whether a part's `material` bits such as the cache-opened flag change without a version bump).
