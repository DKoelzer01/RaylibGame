---
id: progression.gotcha-contraption-parts-stop
title: A contraption's parts list is the conducting walk: a shaft, slab or ladder stops it, so parts are not everything geometrically connected
kind: gotcha
area: progression
topics: [contraption, assembly, plots]
sources: ["src/engine/contraption.cpp:ConnectedParts", "src/engine/contraption.cpp:Conducts", "src/engine/contraption.h:ConnectedParts", "#3839"]
paths: [src/engine/contraption.cpp, src/engine/contraption.h]
confidence: code-verified
supersedes: []
verified: 2026-12-14 a21b7d48 kb-progression-contract-cards-3893j
status: draft
---
**Symptom.** A contraption misses parts that look attached: a shaft, slab or ladder beyond the anchor never joins, and the saved `contraption` line ends with fewer part indices than the geometry suggests.

**Cause.** `parts` is `ConnectedParts`, a breadth-first walk that enters a neighbour only when every cell of its `Plot::Footprint` is full (`Conducts`); a part that is not full (a turning shaft, a slab, a ladder) or removed (`PartType::Count`) stops the walk (the `ConnectedParts` comment in src/engine/contraption.h). Tests pin it: `ConnectedPartsWalksFacesStopsAndDeadAnchors` (a shaft at (0,1,0) stops the +y walk; a cube beyond is never reached) and `UpdateExtendsPoweredPistonRettractsAndReleasesDeadAnchor` (expects parts == {0}, "the shaft does not conduct").

**What to do.** Compute expected parts lists by hand-tracing the walk: stop at the first part whose footprint is not full. Never assume geometric connectivity.
