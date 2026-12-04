---
id: core.gotcha-camera-inside-terrain
title: A test camera inside terrain looks like a rendering bug
kind: gotcha
area: core
areas: [core, lighting]
topics: [tests, camera, rendering, scenarios]
sources: [src/space/scenario.h:ScenarioDef::expectNoClip, src/space/scenario.h:ScenarioCtx::camera, "docs/notes/testing.md", "CLAUDE.md Testing", "#1428", "#1442"]
paths: [src/space/scenario.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
Symptom: a capture shows black tubes, missing faces or see-through ground; it is reported as a renderer bug.

Cause: the bench or scenario camera sits inside solid ground. #1428 (black cave-passage shapes) was a view 26 m inside
a hill.

What to do:
- Before blaming the renderer, check the eye is in open air. Every scenario reports `camera_inside_solid_frames` and
  `player_inside_solid_frames`; with `s.expectNoClip = true` such a frame turns a PASS into a FAIL (#1442).
- Set the camera each frame with `c.camera(eyeLocal, targetLocal, upLocal)` (body-local points) or `world.camera.*`;
  placing the **player** every frame keeps the loading screen up (testing.md).
- The camera shows what the test tests and follows it when it moves (user, 2026-11-16).
- Fix the test (jump, turn, lift the camera), not the feature.
- Look at the contact sheet yourself before claiming a visual fix, and report the capture path (#478).
