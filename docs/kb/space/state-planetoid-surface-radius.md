---
id: space.state-planetoid-surface-radius
title: PlanetoidField surface radius per direction lies in [0.47R, 0.97R]
kind: state
area: space
topics: [terrain, tests]
sources: [src/engine/voxel.cpp:PlanetoidField, src/engine/voxel.h]
paths: [src/engine/voxel.cpp, src/engine/voxel.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1b75574b kb-factcheck
status: draft
---
`PlanetoidField::baseDensity` (`src/engine/voxel.cpp`) is `ISO_LEVEL + DENSITY_GRADIENT * (radius * MEAN_SURFACE + displacement
- d)` with `ISO_LEVEL` 0.5, `DENSITY_GRADIENT` 0.25 and `MEAN_SURFACE` 0.72 (`src/engine/voxel.h`), where displacement is
`radius * 0.25 * fractal(4, ...)`, bounded by +/- 0.25 R. Without terrain edits, the surface (density == `ISO_LEVEL`) along any
direction thus sits within R * (0.72 +/- 0.25) = [0.47R, 0.97R], so a unit-test probe at 0.72 R on a seeded `PlanetoidField` is
within about 0.25 R of it along that direction. (Formula read in the source; the range is derived, not run.)
