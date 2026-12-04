---
id: terrain.density-field
title: How a planet's density is computed
kind: subsystem
area: terrain
topics: [density, caves, terrain]
sources: [src/engine/voxel.h:gTerrain3D, src/space/main.cpp, src/engine/voxel.h:DensityField, src/engine/voxel.h:PlanetField, src/engine/voxel.cpp:PlanetField::densityNear, src/engine/voxel.cpp:PlanetField::baseDensityBlock, resources/compute/terrain_density.comp]
paths: [src/engine/voxel.h, src/engine/voxel.cpp, resources/compute/terrain_density.comp, resources/compute/terrain.glsl]
confidence: code-verified
supersedes: [terrain.gotcha-3d-band-off-with-erosion]
verified: 2026-12-04 b86e3ffe Terrain
status: reviewed
---
`DensityField::density(p, deltas, footprint)` = `baseDensity(p)` + `deltas->sample(p)` (the edits). Solid where the
result >= `ISO_LEVEL` (0.5). `footprint` is the sample spacing in metres: coarser LODs pass a larger footprint and get
less detail.

For a planet everything near the surface goes through one private function, `PlanetField::densityNear`. Its comment
says why: "shared by single samples and blocks so both agree exactly". Given the surface radius under the point and
the point's distance d from the centre:
- base value: `ISO_LEVEL + DENSITY_GRADIENT * (surface - d)` (surface and d in metres: 0.25 per metre);
- the 3D band (overhangs) from 16 m below to 50 m above the height map (`kBand3DBelow`, `kBand3DAbove`), only when
  `gTerrain3D` is on (see the trap below);
- detail noise within 6 m of the surface, scaled down inside river channels (by `1 - river`);
- rock features for depth between -14 m and 3 m, pushed away from river channels;
- caves: `caveDistance` carves where the distance is under `2 * max(footprint, 1) + 2`; rubble (`solid`) is added
  after the carve;
- floating islands more than 15 m above the ground (not on moons).

Other virtuals of `DensityField` that callers rely on: `material` / `materialLod` / `materialSky`, `editable(p)`
(false in the mantle), `maxRadius` / `minRadius` (the LOD skips nodes outside them), `occluderRadius` (horizon
culling), `seaLevelRadius`, `baseDensityBlock` (a whole block at once).

**Trap: the 3D band is off in the default world.** `voxel.h` declares `gTerrain3D = true`, but `src/space/main.cpp`
sets it false when erosion is on (the default) unless `RAYLIBGAME_3D=1`. In the game as shipped the band does nothing;
a `PlanetField` built without `main.cpp`'s env parsing (unit tests) sees the header default (inferred, not checked per
test). The band is not dead code: the user's rulings allow overhangs from a noise field (2026-11-19) and placed
ones too (2026-11-29, #999), and this band is the noise candidate. Do not delete it or switch it on by default
without the user. Check `gTerrain3D` in the run you measure.

`PlanetField::setSandbox()` makes a flat plane at `kSandboxHeight` (50 m) with no rivers, caves or sea; sim benches
use it (`--sandbox`).

The compute shader repeats `densityNear` (`terrain_density.comp`). A new term goes into both, in the same order of
operations (`terrain.invariant-cpu-gpu-bit-exact`). Do not add a second code path that computes density for single
samples differently from blocks: collision and raycasts use single samples, meshes use blocks, and they must agree.
