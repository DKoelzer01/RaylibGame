---
id: tools-and-ci.switch-scenario-no-render
title: RAYLIBGAME_SCENARIO_NO_RENDER - scenarios that take no picture skip drawing
kind: switch
area: tools-and-ci
topics: [scenarios, env, runner, rendering]
sources: [src/space/scenario.cpp:Scenario_PrepareArgs, src/space/scenario.cpp:NeedsPictures, .github/workflows/selfhosted.yml, docs/notes/testing.md, "#2130"]
paths: [src/space/scenario.cpp, .github/workflows/selfhosted.yml]
confidence: code-verified
supersedes: []
verified: 2026-12-22 bc98a9e3 kb-cards-1222 (coordinator-22)
status: reviewed
---
Read with `EnvFlag("RAYLIBGAME_SCENARIO_NO_RENDER")` in `scenario.cpp:Scenario_PrepareArgs`. **Default: off** (unset,
empty, `0`, `false`, `off`).

When on, a scenario draws nothing if it keeps no recording and `scenario.cpp:NeedsPictures` says it takes no picture.
A scenario that calls for a shot, or is in the visual, light or perf areas, still draws.

Who sets it: `.github/workflows/selfhosted.yml` sets `1` for every run, the nightly and
weekly ones included (drawing all, they did not finish inside the step's time limit). The sandbox is used with it on for 3x flake comparisons
(`docs/notes/testing.md`).

Effect on a spec: a scenario that passes on a PR tier has not proven anything about drawing. A scenario whose check
depends on a drawn frame must take a picture (then it draws everywhere), not rely on the nightly.
