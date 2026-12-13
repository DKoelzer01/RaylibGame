---
id: progression.contract-layoutmsg-rebuild
title: The LayoutMsg rebuild contract in Factory::Sync: order, triggers, cacheable per-part state
kind: contract
area: progression
topics: [factory, layout, determinism]
sources: [src/engine/factory.cpp:Factory::Sync, "#854"]
paths: [src/engine/factory.cpp, src/engine/multiblock.cpp, src/space/hostserver.cpp, src/engine/plots.cpp, src/engine/rotationplot.cpp, src/engine/deposits.cpp, src/engine/voxel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 kb-layout-core-3893i-p1
status: draft
---
**The contract.** `Factory::Sync` (src/engine/factory.cpp) rebuilds a changed plot's entire `LayoutMsg` from its parts; three rules bound any incremental or cached rebuild.

**Order is load-bearing.** The part scan pushes into `LayoutMsg`'s parallel vectors (`machines`, `machineCells`, `machineVariant`, `machineTier`, `machineDrill`, `machineHatch`, `conveyors`, `cables`, `belts`, `rotation`) in ascending part-index order; `ApplyLayout` consumes them in vector order (`BuildNets`, `BuildBelts`). The anonymous per-plot `StateHash(ps)` (src/engine/factory.cpp) mixes machines in `ps.machines` vector order (= construction order), so reordering a message's vectors - even with identical content - changes the state hashes and the construction order; the aggregate `Factory::StateHash` sorts the per-plot hashes by (body, plot) and adds `depositLeft`. An incremental or cached rebuild must emit parts in the same order as the full scan: ascending part index; iterating a `std::map<int, contrib>` at emit time gives exactly that order. See `progression.gotcha-statehash-coverage` (what `StateHash` does not cover) and `progression.factory-thread-and-tick` (the thread and tick order).

**Rebuild triggers beyond part edits.** `Factory::Sync` rebuilds when `sentVersions` misses, `pl->version` changed, or `sentFormed[key] != formedHash`; `formedHash` is an FNV-1a hash of `pl->formed` computed inside `Factory::Sync`. Three paths change a plot without a part edit: (1) `Multiblock_SetFormed` (src/engine/multiblock.cpp, called from the hostserver Form op) mutates `plot.formed` with no version bump; the `formedHash` gate catches it. (2) refundTo (#854): hostserver sets `plot->refundTo = session` immediately before `plot->remove` in the Remove branch of `OnPartRequest` (src/space/hostserver.cpp); the assignment itself bumps no version (the remove does); Sync copies it into `L.refundTo` and zeroes `pl->refundTo`. (3) Belt edits: `Plot::addRun`, `addBelt`, `removeBelt` (src/engine/plots.cpp) and `PlotSet::adopt` bump the version while touching no part. Consequence: an incremental (cached) rebuild must re-run the structures loop, the refundTo read and the belts copy unconditionally on every rebuild; only the per-part contributions are cacheable, never the whole message.

**What a per-part cache may rely on.** Everything `Factory::Sync`'s part scan reads for one part is a pure function of (the part, static tables, the plot's fixed basis): `RotationPlot_Describe` (src/engine/rotationplot.cpp) reads only `part.type`, `part.orient` and `Plot::Footprint`; the drill fields read `Deposits_All` (src/engine/deposits.cpp: a function-local static, loaded once, never mutated), `OreFamilies_All` and `PlanetField::depositBelow` (src/engine/voxel.cpp: the static vein grid via `depositOf` plus the base position and reach), and the plot basis via `Plot::toBody` (src/engine/plots.cpp). The cache must be per-plot (a part index means nothing without its plot) and must be cleared by `Factory::Reset` (src/engine/factory.cpp, which also clears `sentVersions`/`sentFormed`).
