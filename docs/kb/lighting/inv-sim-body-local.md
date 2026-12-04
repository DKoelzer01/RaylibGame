---
id: lighting.inv-sim-body-local
title: Simulation reads body-local doubles, never renderOrigin
kind: invariant
area: lighting
topics: [precision, plan11, static-checks]
sources: [tools/ci/static_checks.sh, tools/ci/render_origin_baseline.txt, src/engine/scene.h:Scene::renderOrigin, src/space/projectiles.h, "docs/notes/testing.md static check 4", "#1412", "#1703"]
paths: [tools/ci/render_origin_baseline.txt, tools/ci/static_checks.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
**Invariant:** gameplay and simulation code keeps positions as body-local doubles (`DVec3`) and does not read `Scene::renderOrigin` or render-space floats. Only drawing code may.

**Why:** render space moves whenever the camera is 1024 m from the origin, differs per player on a server (`RenderOriginScope`), and a float is millimetres coarse at planet radius. State kept in it jumps or drifts.

**Guard:** static check 4 counts the word `renderOrigin` per source file against `tools/ci/render_origin_baseline.txt`. A rise, or a new file using it, gives a warning (not yet an error). Refresh the baseline only for a draw-side use: `bash tools/ci/static_checks.sh --render-origin-baseline`.

**If broken:** objects jump when the origin rebases, a server judges a remote player from the host's place (#1360 did this for air), projectiles miss far from spawn.

**In a spec:** say "position: body-local DVec3" for anything stored; unit tests that need a scene for this use `UnitTest::FieldOnlyScene()`.
