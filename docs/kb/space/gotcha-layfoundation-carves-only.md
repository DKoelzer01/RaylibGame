---
id: space.gotcha-layfoundation-carves-only
title: "BuildTool_LayFoundation carves the ground under a part but never adds it: parts on cut pads or slopes float"
kind: gotcha
area: space
topics: [build-tool, terrain, foundation, plots]
sources: [src/space/buildtool.cpp:BuildTool_LayFoundation, "#1167", terrain.contract-terrain-edit-box]
paths: [src/space/buildtool.cpp, src/space/structures.cpp, src/space/rocket.cpp, src/space/events.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1b75574b kbs1-g2
status: draft
---
**Symptom.** A part placed by the build tool floats above the ground - on a site pad or batter cut, on a slope.

**Cause.** `BuildTool_LayFoundation` (src/space/buildtool.cpp) only carves, it never adds ground: per footprint cell, if the density at the centre or any of the 8 corners is at or above ISO_LEVEL it pushes one `TerrainEdit{carve = true, box = true}` per solid cell, batched through foundationBatch (#1167) or `ApplyTerrainEdits(EditCause::Structure)`. A part whose base cells sit above the edited ground is left floating. Callers: `BuildTool_ApplyPart` and the decor move in `BuildTool_Update` (buildtool.cpp), the per-part pass in structures.cpp, rocket.cpp, events.cpp.

**What to do.** Grounding a part needs a TerrainEdit *fill* under it; fill+paint only colours ground the fill adds (see terrain.contract-terrain-edit-box). LayFoundation never does that.
