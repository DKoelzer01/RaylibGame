---
id: core.render-origin-drawing-only
title: renderOrigin is for drawing only; a static check counts its uses per file
kind: invariant
area: core
topics: [floating-origin, static-checks, frames, plan-11]
sources: [src/engine/scene.h:Scene::renderOrigin, tools/ci/static_checks.sh, tools/ci/render_origin_baseline.txt, "#1412", "#2113"]
paths: [src/engine/scene.h, tools/ci/static_checks.sh, tools/ci/render_origin_baseline.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
`Scene::renderOrigin` (DVec3, scene.h) is the floating origin: render space = world - renderOrigin. It is re-centred on
the camera when the camera strays `originRebaseDistance` (1024 m) from it (`updateFloatingOrigin`). So a render-space
float position changes meaning between frames.

Rule: simulation code reads body-local or absolute doubles, never `renderOrigin`. Drawing code may use it.

Enforced by static check 4 (tools/ci/static_checks.sh): each file's count of the word `renderOrigin` is compared with
`tools/ci/render_origin_baseline.txt`; a count that rises, or a new file using it, is a **warning** (planned to become
an error with Plan 11 F8, #2113). A drawing change that truly needs one more use refreshes the baseline with
`tools/ci/static_checks.sh --render-origin-baseline`.

If broken: state stored in render space jumps when the origin rebases; the CI summary lists "renderOrigin uses rose".
