---
id: terrain.gotcha-sampleblock-axis-aligned
title: sampleBlock only reaches world-axis-aligned lattices
kind: gotcha
area: terrain
topics: [density, block-sampling, fluids]
sources: [src/engine/voxel.cpp:PlanetField::sampleBlock, src/engine/fluid.cpp:Site::cellPoint, src/engine/fluid.cpp:Classify, "#3618"]
paths: [src/engine/voxel.cpp, src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 af46558e kb-cards
status: draft
---
`sampleBlock` computes sample points as world-axis offsets from the block origin (`o + (x, y, z) * stride`), output z-outermost, x-innermost. It can only evaluate axis-aligned point sets.

Fluid brick cell centres lie on the site frame: `Site::cellPoint(fi, fj, fk) = origin + e*(fi*cs) + n*(fj*cs) + u*(fk*cs)` with arbitrary unit axes e/n/u and `cs` = `WaterField::CellSize()` = 0.25 m. Only the `ReclassRig` test frame happens to be axis-aligned. So a drop-in `baseDensityBlock` replacement for `Classify`'s column pass (one `baseDensity` per cell centre, 4096 per 16^3 brick) hits the cell centres only on an axis-aligned lattice. Otherwise the brick needs relaying out or a new sampling entry point. It is also not bit-identical to per-point sampling (see terrain.block-sampling).

**Not:** do not assume a block-path speed-up applies to the fluid classifier because the sample counts match.
