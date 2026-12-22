---
id: lighting.switch-no-render
title: "RAYLIBGAME_SCENARIO_NO_RENDER=1: scenarios skip all drawing"
kind: switch
area: lighting
topics: [scenarios, runner, env, rendering]
sources: [src/space/scenario.cpp:NeedsPictures, src/space/scenario.h:ScenarioDef, src/engine/scene.cpp:Scene::drawScene, src/engine/headless.h:NoRender, tests/scenarios/fx_dust_near_eye.cpp, .github/workflows/selfhosted.yml, "#2130"]
paths: [src/space/scenario.cpp, src/space/scenario.h, src/engine/scene.cpp, src/engine/headless.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 bc98a9e3 kb-cards-1222 (coordinator-22)
status: reviewed
---
**What it does.** `RAYLIBGAME_SCENARIO_NO_RENDER=1` (`EnvFlag`, scenario.cpp; default off; all the runner's runs set it, the nightly and weekly ones included) applies to a scenario run that keeps no recording and whose scenario needs no pictures. Then `NoRender()` is true and `Scene::drawScene` returns after the camera and light direction updates: no `onSubmitModels`, `onDraw3D`, `onDraw3DLate`, shadow maps or composite. Simulation and streaming still run.

**Symptom when forgotten:** draw counters (`Translucent_LastCount`, `ArtDraw_LastCount`, `Particles_DrawnCount`) stay 0 and `c.shot` fails, on the runner only.

**Who draws anyway (`NeedsPictures`):** `s.needsRender = true`, the `visual` tag, a legacy bench, or a name starting with `visual/`, `light/` or `perf/`. So an `fx/` or `render/` scenario that reads the screen or a draw counter sets `s.needsRender = true` (as `fx/dust-near-eye` does).

**Do not:** put logic a headless test needs inside a draw function. Where a scenario runs at all: `lighting.test-map-where-tests-run`.
