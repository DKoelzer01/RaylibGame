---
id: ui-ux.gotcha-creature-spawn-stepdown
title: Teleporting a scenario player to a far surface point: the tangent point floats above the ground; step down to find it
kind: gotcha
area: ui-ux
topics: [scenarios, creatures]
sources: ["tests/scenarios/creatures_spawn_region.cpp:39", "#3679", "#470"]
paths: [tests/scenarios]
confidence: code-verified
supersedes: []
verified: 2026-12-12 2514bd7c kb-ui-cards-redo
status: draft
---
On a curved body a point "2 km along the surface" taken as a tangent offset floats above the ground: the surface drops about d^2/(2R) below the tangent point (~33 m at d = 2 km on a body of R = 60 km). A scenario that moves the player or spawns creatures far away and back (e.g. #3679's terrain/lod-pit-return) must find the ground first: start at the tangent point and step down along -up in small steps (0.25 m) until body->densityAt(q) >= ISO_LEVEL, then place at q + up*0.3 (the pattern in tests/scenarios/creatures_spawn_region.cpp:39). Placing exactly at the tangent point drops the player or leaves it inside the air gap.
