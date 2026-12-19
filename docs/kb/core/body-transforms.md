---
id: core.body-transforms
title: Planetoid transforms: which toLocal / toWorld / model function to use
kind: subsystem
area: core
topics: [doubles, transforms, rendering, frames]
sources: [src/engine/worldtypes.h:Planetoid, src/engine/world.cpp:Planetoid::toLocalD, src/engine/world.cpp:Planetoid::toWorldD, src/engine/world.cpp:Planetoid::toLocalOf, src/engine/world.cpp:Planetoid::localModel, src/engine/frames.cpp:Frames_On]
paths: [src/engine/worldtypes.h, src/engine/world.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
A body (`Planetoid`, src/engine/worldtypes.h) has its own voxel space ("body-local"): origin at the centre, axes that
turn with the body. The member functions that cross between spaces:

| function | from -> to | use it for |
|---|---|---|
| `Vector3 toLocal(Vector3 world)` / `toWorld(Vector3 local)` | render space (float) <-> body-local | drawing and old float paths only |
| `DVec3 toLocalD(const DVec3& worldAbs)` / `toWorldD(const DVec3& local)` | absolute world (double) <-> body-local (double) | simulation, anchors, chunk placement: exact far from the centre |
| `Vector3 toLocalOf(const DVec3& worldAbs, const DVec3& renderOrigin)` | absolute world point -> body-local float | gameplay readers of `player.position` |
| `DVec3 toLocalRenderD(Vector3 renderPos, const DVec3& renderOrigin)` | render-space point -> body-local double | aim rays from the camera into plots |
| `Matrix chunkModel(const Chunk&, const DVec3& renderOrigin)` | chunk -> render space | terrain chunk draw; translation computed in double |
| `Matrix localModel(const DVec3& anchorLocal, const DVec3& renderOrigin)` | body-local anchor -> render space | anything drawn relative to an anchor: foliage batches, plots and machine models, shots, flares, spell effects |
| `dirToLocal` / `dirToWorld`, `rotationQuat()` | directions only (rotation, no translation) | normals, velocities, riding with the spin |
| `surfaceVelocity(Vector3 renderPoint)` | velocity of the body-fixed point at a **render-space** point | carrying things with the spin |

Facts:
- `toLocalD` subtracts `worldPos` in double, applies the transposed rotation and divides by `scale` (world.cpp).
- `toLocalOf` returns `toLocalD(worldAbs).toFloat()` when `Frames_On()`, else the float path
  `toLocal((worldAbs - renderOrigin).toFloat())`; frames are on by default since F8a (#2114) (`water.switch-frames`).
- `localModel` is `ChunkPlacer(*this, renderOrigin).modelAt(anchorLocal)`: the same double-precision placement the
  terrain uses. A float `toWorld` 60 km out steps ~4 mm and jitters (#271, #284: comments in projectiles.cpp, flares.cpp).
- `dirToLocal` / `dirToWorld` normalise their result: each applies `BodyRotationOf` and returns `Vector3Normalize(...)` (world.cpp), so a direction is always unit length afterwards - rescale by the input's `Vector3Length` first when the magnitude matters.

The pattern for drawing something on a body: keep its vertices relative to a body-local anchor (small floats), and
build the model matrix each frame with `localModel(anchor, world.renderOrigin)`.

Do not:
- pass body-local coordinates to a function that takes a render-space point (`surfaceVelocity` did that in a bench and
  killed the player: docs/notes/testing.md, bench gotchas);
- build a model matrix from float world positions on a planet;
- add `renderOrigin` uses to simulation code (`core.render-origin-drawing-only`).
