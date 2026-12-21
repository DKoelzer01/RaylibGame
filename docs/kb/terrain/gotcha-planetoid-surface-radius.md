---
id: terrain.gotcha-planetoid-surface-radius
title: PlanetoidField surface sits at 0.72*radius + displacement; maxRadius() is the bounding radius
kind: gotcha
area: terrain
topics: [density, planetoid, tests, collision]
sources: [src/engine/voxel.cpp:PlanetoidField::baseDensity, src/engine/voxel.h:PlanetoidField]
paths: [src/engine/voxel.cpp, src/engine/voxel.h]
confidence: code-verified
supersedes: []
verified: 2026-12-12 af46558e kb-cards
status: draft
---
`PlanetoidField::baseDensity` is `ISO_LEVEL + DENSITY_GRADIENT * (radius * MEAN_SURFACE + displacement - d)`, with `DENSITY_GRADIENT` = 0.25 and `MEAN_SURFACE` = 0.72. The surface (density = `ISO_LEVEL`) therefore sits at `0.72 * radius + displacement`, not at `maxRadius()`, which returns the bounding radius, thousands of metres above the mean surface.

A unit-test fixture body probed at `maxRadius() + 5` is in air far up: for a radius-60000 body the cached surface distances are about 1.8-31.8 km, and the air gradient is uniform (0.25 per unit), so `TerrainSurfaceDistance` returns `ok = true` everywhere. That is useful for collision-cache A/B tests (entries far from any terrain change), but those distances are never near-surface ones.

**Not:** do not place a test "on the ground" at `maxRadius()`; compute the surface from `MEAN_SURFACE` and the displacement.
