---
id: lighting.inv-render-matrix-at-draw
title: Build render-space matrices inside the draw, not before it
kind: invariant
area: lighting
topics: [rendering, precision, scenarios, fx]
sources: [src/space/wardfx.h:WardFxAt, src/engine/worldtypes.h:Planetoid::localModel, "handoff 2026-12-01 Lighting", "#2776"]
paths: [src/space/wardfx.h, src/engine/scene.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
**Invariant:** a render-space `Matrix` or `Vector3` (anything made with `world.renderOrigin`, `localModel`, `toWorld`) is built in the same frame's draw that uses it. Code that runs earlier (a gameplay step, a scenario step, a network handler) passes the body and a body-local `DVec3` instead.

**Why:** between the step and the draw the world updates: the body moves along its orbit and spin, and the origin may rebase. A matrix built in the step is one frame stale.

**If broken:** the effect is drawn metres from where it should be at orbital speed; it looks fine in a sandbox and wrong on a planet. Found with ward domes (#2776).

**Pattern:** `WardFxAt` accepts either form and its header says to use the body form outside the draw. `ArtDraw_Submit`'s `toRender` is safe because `onSubmitModels` runs inside `drawScene`.

**Do not:** cache `localModel(...)` in an object between frames.
