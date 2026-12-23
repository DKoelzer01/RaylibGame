---
id: progression.gotcha-contraption-parts-stop
title: "A contraption's parts list is the conducting walk: a shaft, slab or ladder stops it, so parts are not everything geometrically connected"
kind: gotcha
area: progression
topics: [contraption, assembly, plots]
sources: ["src/engine/contraption.cpp:ConnectedParts", "src/engine/contraption.cpp:Conducts", "src/engine/contraption.h:ConnectedParts", "#3839"]
paths: [src/engine/contraption.cpp, src/engine/contraption.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 37dbf6d2b kb-progression1-factcheck
status: draft
---
**Symptom.** A contraption misses parts that look attached: a shaft, slab or ladder in the load never joins, and a lifted drive's part list (also in its saved `contraption` line) holds fewer indices than the geometry suggests.

**Cause.** `parts` comes from `Contraption_BodyParts`, which runs `ConnectedParts` from the part in front of the drive and never through the drive: a breadth-first walk that enters a neighbour only when every cell of its `Plot::Footprint` is full (`Conducts`); a part that is not full (a turning shaft, a slab, a ladder) or removed (`PartType::Count`) stops the walk (the `ConnectedParts` comment in src/engine/contraption.h). A test pins it: `ConnectedPartsWalksFacesStopsAndDeadAnchors` in src/engine/contraption.cpp (a shaft at (-1,0,0) stops the -x walk; the cube beyond it is not reached).

**What to do.** Compute expected parts lists by hand-tracing the walk: stop at the first part whose footprint is not full. Never assume geometric connectivity.
