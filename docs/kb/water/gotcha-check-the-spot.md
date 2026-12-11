---
id: water.gotcha-check-the-spot
title: A water test or capture can pass or show nothing because of where it stands
kind: gotcha
area: water
topics: [tests, rivers, captures]
sources: ["docs/notes/incidents.md 2026-11-22", "#1512", "#1438", "#190"]
paths: [tests/scenarios, src/space/main.cpp]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 fa7f157d water-session
status: reviewed
---
Two incidents on 2026-11-22 (docs/notes/incidents.md):
- A river-widening change "showed no change" on the slideshow's river. The spot was a river **head**: narrow by design,
  7 cm of water, under one fluid cell, so nothing was drawn.
- `--test-flow-sea` had "passed" on a river mouth since #190. Its shore walk used `waterSourceAt`, which never reports
  the sea, so every sea pick stopped 2 m out; only a river in the way gave a real channel. Re-baselined at a real sea
  spot (#1512 (--test-flow-sea re-baseline); still a known-failures line).

What to do: before trusting a water result, print what the pick actually is: `waterSourceAt(dir).kind` and `.level`,
the ground height, and remember the sea is "bed under `seaLevelRadius()`", not a `waterSourceAt` kind. Check a visual
change on the case the user sees, not only at the test's spot.
