---
id: water.water-density-iso
title: Simulated and generated water share one density convention
kind: invariant
area: water
topics: [rendering, mesher]
sources: [src/engine/waterfield.cpp:ChunkSampler::density, src/engine/waterfield.cpp:ChunkSampler::openSurface, src/engine/voxel.cpp:MeshChunkWater, src/engine/waterfield.h:WaterField::ChunkSampler]
paths: [src/engine/waterfield.cpp, src/engine/waterfield.h, src/engine/voxel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 fa7f157d water-session
status: reviewed
---
Every water density sample the mesher marches is `ISO_LEVEL + DENSITY_GRADIENT * (surface - height)`, in metres, wet
when >= `ISO_LEVEL`:
- simulated (`ChunkSampler::density`): surface and sample height in site cells, times `CellSize()`; a cell's surface is
  `cell + (ground share + drawn fill) / 255`; a dry column reads as a surface half a cell under the sample;
- generated (`MeshChunkWater`): `level - |p|`, level = sea radius + `WaterSurface::Reader::drawLevel`; dry =
  `ISO_LEVEL - DENSITY_GRADIENT`.

`density` returns false where no published brick covers the point; the mesher then uses the generated value.

Why: with the same iso and gradient, water the simulation holds at the generated level lies on the same plane, so the
brick border shows no seam. The mesher's 0.25 m coarse-sampling margin is written in `DENSITY_GRADIENT` units too.

Do not change the gradient, the iso or the units on one side only.
