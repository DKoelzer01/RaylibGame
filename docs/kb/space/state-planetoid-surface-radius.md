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
verified: 2026-12-12 ddcb6fa9 kb-review-6
status: draft
---
`PlanetoidField::baseDensity` (`src/engine/voxel.cpp`) is `ISO_LEVEL + DENSITY_GRADIENT * (radius * MEAN_SURFACE + displacement
- d)` with `ISO_LEVEL` 0.5, `DENSITY_GRADIENT` 0.25 and `MEAN_SURFACE` 0.72 (`src/engine/voxel.h`), where displacement is
`radius * 0.25 * fractal(4, ...)`, spanning +/- 0.25 R. The surface (density == `ISO_LEVEL`) along any direction thus sits at
R * (0.72 +/- 0.25) = [0.47R, 0.97R]. A probe at 0.72 R stays near the surface for any seed, with a noise-dominated
gradient bounded away from zero, so `TerrainSurfaceDistance` succeeds (its `glen < 1e-5` guard does not trip). Useful for
placing probes in unit tests on a seeded `PlanetoidField`. (Formula read on staging; the numeric range is derived, not run.)
