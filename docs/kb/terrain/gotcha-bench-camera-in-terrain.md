---
id: terrain.gotcha-bench-camera-in-terrain
title: A camera inside the ground looks like a rendering bug
kind: gotcha
area: terrain
topics: [benches, captures, caves, camera]
sources: ["docs/notes/incidents.md", "#1428", "#2502", "#2623", "#1442", tests/scenarios/caves_cavern_view.cpp]
paths: [tests/scenarios/caves_cavern_view.cpp, src/space/main.cpp]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 b5be3c6c terrain-verify
status: draft
---
Symptom: black shapes hanging over distant terrain, a view through the world, pale fog with no terrain, or a capture
flagged CLIPPED (#1442).

Causes seen, none of them rendering faults:
- #1428: the cave-mouth shot put the camera inside the ground; the black shapes were cave passages seen from within
  rock.
- #2502: `caves/cavern-view`'s camera sat 0.5 m from a pillar. Fixed in the scenario (`s.expectNoClip = true`, the
  nearest spot with 2 m of open space).
- #2623: one look inside a connector drew no terrain: the LOD round the eye was still coarse after a jump (#2723).

What to do: fix the bench, not the feature. Move, lift or turn the camera; wait for level 0 at the eye after a
teleport; set `RAYLIBGAME_CAMERA_LIGHT=1` in cave views (the view scenarios do). A view scenario asserts little
beyond its feature existing: look at the contact sheet yourself.
