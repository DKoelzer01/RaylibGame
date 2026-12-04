---
id: lighting.render-origin
title: Floating render origin and localModel: drawing at planet scale
kind: subsystem
area: lighting
topics: [rendering, precision, plan11, frames]
sources: [src/engine/scene.cpp:Scene::updateFloatingOrigin, src/engine/scene.h:RenderOriginScope, src/engine/worldtypes.h:Planetoid::localModel, src/engine/worldtypes.h:Planetoid::toLocalD, tools/ci/static_checks.sh, "#1412", "#1360", "#1703"]
paths: [src/engine/scene.cpp, src/engine/scene.h, src/engine/worldtypes.h, tools/ci/render_origin_baseline.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
A float is 4-8 mm coarse at 60 km from a body's centre, so the game keeps two kinds of position.

- **Body-local doubles** (`DVec3`): where things are. Simulation, saves and network use these.
- **Render space** (float `Vector3`): position minus `Scene::renderOrigin` (a `DVec3`), used only to draw.

**The origin.** `Scene::updateFloatingOrigin()` adds the camera position to `renderOrigin` when the camera is 1024 m (`originRebaseDistance`) or more from it, subtracts it from the camera position and target and calls `syncRenderPositions()` (each Object's float `position` = `worldPos - renderOrigin`). `Scene::setCameraWorld(position, target)` and `cameraWorld()` take and return absolute doubles.

**Planetoid conversions (worldtypes.h).**
- `toLocal(Vector3)` / `toWorld(Vector3)`: render-relative floats. Fine near the camera, wrong for stored positions.
- `toLocalD` / `toWorldD`: absolute doubles.
- `toLocalOf(worldAbs, renderOrigin)`, `toLocalRenderD(renderPos, renderOrigin)`: forms that take the origin as an argument.
- `Matrix localModel(const DVec3& anchorLocal, const DVec3& renderOrigin) const`: the model matrix for geometry placed relative to a body-local anchor. This is how a thing at a body-local position is drawn: build vertices or an object transform near the anchor, multiply by `localModel(anchor, world.renderOrigin)`.
- `chunkModel(chunk, renderOrigin)` does the same for terrain chunks.

**RenderOriginScope** (scene.h): RAII; moves the origin, camera and `atmosphere.centre` to a given centre and restores them. A server uses it to step each remote player from that player's place (#1360). Unit test `RenderOriginScope.TheAtmosphereMovesWithTheOrigin`.

**The ratchet.** Static check 4 counts whole-word `renderOrigin` per file under src against `tools/ci/render_origin_baseline.txt`; a higher count or a new file gives a warning, not a failure (the script says it becomes an error once Plan 11 has moved simulation code off it). Refresh on purpose with `bash tools/ci/static_checks.sh --render-origin-baseline`.

**Do not:** store a render-space position or matrix across frames (`lighting.inv-render-matrix-at-draw`); read `renderOrigin` in simulation code (`lighting.inv-sim-body-local`). Body frames (Plan 11): see `water.body-frames`.
