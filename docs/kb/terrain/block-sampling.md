---
id: terrain.block-sampling
title: Block sampling and the shared height grid
kind: subsystem
area: terrain
topics: [density, blocks, seams]
sources: [src/engine/voxel.cpp:PlanetField::prepareBlock, src/engine/voxel.cpp:ChunkBlockOf, src/engine/voxel.h:PlanetField, "#251", "#2152", "#2744"]
paths: [src/engine/voxel.cpp, src/engine/voxel.h]
confidence: code-verified
supersedes: [terrain.invariant-samples-and-blocks-agree]
verified: 2026-12-04 b86e3ffe Terrain
status: reviewed
---
A chunk's densities are sampled as one block. `ChunkBlockOf(key)` gives the block: `E = CHUNK_SIZE + 4` samples per
axis (36), origin one stride below the node's origin, `stride = key.stride()`, `footprint = max(stride, 1 m)` (terrain
keeps no detail finer than 1 m; finer nodes exist for edits). The extra layers give normals by central differences
and make neighbours see the same samples on their shared face.

`PlanetField::prepareBlock(o, stride, S, fp, grid)` builds a `BlockGrid`: a height map on a gnomonic grid on the cube
face of the block's direction. Every sample on one line from the planet's centre shares one height, so a block needs
about 36^2 `elevation` calls instead of 36^3. Each node also stores a `Column3D` (3D band strength, `wet` for cave
water, `river` channel weight). `sampleBlock` (CPU) or `terrain_density.comp` (GPU) then interpolate the grid
bilinearly and run `densityNear`.

Rules that keep chunk seams closed:
- Grid nodes sit on the face's **global lattice** and are cached in `GridNodeCache` (sharded, `kShardCap` = 16,384
  nodes a shard), keyed by lattice index, footprint and face. Neighbouring blocks read the same nodes (#251).
- A sample's grid position is computed from the global index `i0`, not from the block's own float minimum (#2152).
  Before that, neighbours interpolated shared samples up to about 0.1 m apart on cliffs and the sky showed through.
- Only the 12 cube edges join two lattices.

`prepareBlock` returns false (the caller takes the per-sample CPU path) for: sandbox worlds; blocks wholly above the
surface band (4 m margin); blocks wholly under the mantle; blocks under the band when `RAYLIBGAME_DEEP_GRID=0`
(#2744); blocks too large for a tangent grid (half diagonal > half the distance to the centre, or a corner past the
face's hemisphere). Grids are capped at 256 x 256 nodes.

**Invariant: single samples and blocks give the same density.** A density read as one sample (collision, raycasts,
digging) and the same point read inside a block (meshes) agree, and neighbouring blocks hold identical values on their
shared face: both paths end in `PlanetField::densityNear`. Unit tests (suite `Voxel`):
`NeighbouringBlocksAgreeOnTheirSharedFace` (memcmp on shared faces at strides 1, 4 and 16 m, pairs on one cube face)
and `BlocksUnderTheLowestGroundGetAGridAndTheSingleSamplesDensity`. If broken: cracks along chunk seams, the player
standing above or below the drawn ground. A block interpolates the height from its grid while a single sample calls
`elevation` itself, so equality holds where the tests check it, not as a general promise at kinks of the height map.
Both tests cover only block-vs-block faces and points under the surface band, where `prepareBlock` returns false and
the block falls back to per-sample `baseDensityLod`. At surface points where the grid IS read, the paths differ in
three terms: (a) the block interpolates the grid height, a single sample calls `elevation(dir, fp)` exactly; (b)
`densityNear` gets an interpolated `Column3D` from the block path but `nullptr` from a single sample, which then
computes `terrain3DColumn` at the point itself; (c) the river term uses the interpolated `col->river`, a single sample
`riverChannel(normalize(p))`. The footprint also differs by caller: the mesher uses `fp = max(stride, 1.0)`, a single
`baseDensity` call `fp = 0`. So a block is not a bit-exact replacement for per-point sampling (e.g. in fluid `Classify`).

Do not compute a block-local grid origin or spacing in floats: use the global index. Do not add a density term to
only one path.
