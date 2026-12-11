---
id: lighting.gotcha-bench-camera-in-terrain
title: A camera inside terrain looks like a rendering bug
kind: gotcha
area: lighting
topics: [benches, scenarios, camera, captures]
sources: ["docs/notes/testing.md", "docs/notes/incidents.md", src/space/scenario.h:ScenarioDef, src/space/cliptelemetry.h, "#1428", "#1442"]
paths: [tests/scenarios, src/space/cliptelemetry.h]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
**Symptom:** a capture shows black shapes hanging over distant terrain, missing ground, or see-through hills (#1428: "black cave-passage shapes hang in the view").

**Cause:** the view was 26 m inside a hill (testing.md). From inside solid ground back faces are culled and cave walls show as dark shapes: the renderer was right, the test was wrong.

**What to do:**
- Every scenario reports `camera_inside_solid_frames` and `player_inside_solid_frames` (#1442, cliptelemetry.h): read them first. `s.expectNoClip = true` turns such a frame into a FAIL.
- Fix the bench, not the feature: lift the camera, jump, turn, or place it from the ground height (`field->elevation`).
- Sim benches use `--sandbox` so terrain cannot get in the way.
- The camera shows what a test tests, and follows it.

**Do not:** file or "fix" a rendering bug from one capture before checking where the camera was.
