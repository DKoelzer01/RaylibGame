---
id: space.state-terra-no-orbit
title: "Terra has no orbit in bodies.txt: its linearVelocity is {0,0,0}"
kind: state
area: space
topics: [bodies, rocket, scenarios]
sources: [resources/data/bodies.txt, src/engine/worldtypes.h, "#3704"]
paths: [resources/data/bodies.txt, src/engine/worldtypes.h]
confidence: code-verified
supersedes: []
verified: 2026-12-12 ddcb6fa9 kb-review-6
status: draft
---
`resources/data/bodies.txt` declares `planet terra position=0,0,0 day=3600` with no `orbit=` key, so Terra has no orbit parent
and its `linearVelocity` stays at the `Planetoid` default {0,0,0} (`src/engine/worldtypes.h`). Luna is `moon luna
orbit=terra,500000,30 day=86400` (a 500,000 m circular orbit around Terra); the star `sol` has `distance=200000000 year=345600`.
For scenario maths: the rocket's velocity relative to Terra is just the global float velocity (no subtraction of a large
body velocity, so no catastrophic cancellation), while the relative position is com minus Terra's `worldPos` in doubles.
