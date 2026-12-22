---
id: tools-and-ci.gotcha-two-world-ready-lines
title: "Scenario and bench 'world ready after' lines measure different spans"
kind: gotcha
area: tools-and-ci
topics: [scenarios, bench, load-time]
sources: [src/space/scenario.cpp:Scenario_Frame, src/space/main.cpp, src/engine/world.cpp, src/engine/startphases.h, "kb proposal 2061"]
paths: [src/space/scenario.cpp, src/space/main.cpp, src/engine/world.cpp, src/engine/startphases.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 8750aac5 kb-cards-1222 (coordinator-22)
status: draft
---
Two lines say "world ready after N s" and the numbers are not comparable.

- `scenario: <name>: world ready after` (Scenario_Frame, src/space/scenario.cpp) is wall time since the scenario harness started (`R.startedAt`) to its first frame: it includes window and GL setup, shaders, erosion bake, rivers, world streaming and the arena.
- `bench: world ready after` (src/space/main.cpp) prints `GetWorldStats().lastGenerationSeconds` (set in src/engine/world.cpp): world generation and streaming only.

For a per-phase split of a scenario's load use its `[Load] phases:` line or the `load` object in results.json (src/engine/startphases.h). Do not report a scenario line against a bench line as a load-time difference.
