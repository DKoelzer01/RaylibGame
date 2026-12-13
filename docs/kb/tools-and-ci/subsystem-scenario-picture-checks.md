---
id: tools-and-ci.subsystem-scenario-picture-checks
title: Scenario picture checks: ScenarioCtx::pictureCheck and the render/picture-sanity views
kind: subsystem
area: tools-and-ci
topics: [scenarios, rendering, picture-metrics]
sources: ["src/space/scenario.cpp:ScenarioCtx::pictureCheck", "src/engine/scenetarget.cpp:SceneTarget_ReadHdr", "#3342", "#3375"]
paths: [src/space/scenario.cpp, src/space/scenario.h, src/engine/scenetarget.cpp, tests/scenarios/picture_views.h, tests/scenarios/render_picture_sanity.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
`ScenarioCtx::pictureCheck(view, PictureLimits)` (src/space/scenario.cpp) is called every frame of a still-camera step; 3 frames make one measurement. It reads the
single-sample HDR resolve texture (before tonemap) with `SceneTarget_ReadHdr` after `SceneTarget_End` (no pass-order change). Per view it records non-finite
pixels (must be 0), over-bright pixels (luma >= 250), speckle pixels (>= 100 over 8 neighbours) and flicker share; a negative limit means report only.
It is a no-op with one note in a no-render run or without the HDR scene target (null GL, RAYLIBGAME_REVZ=0), so a headless sandbox run passes without checking.

Scenarios: `render/picture-sanity` (noon: surface, water to the horizon, cave mouth) and `render/picture-sanity-night` (sun -30), views listed in
tests/scenarios/picture_views.h. Two scenarios because `--sun-elev` is fixed at startup. Limits are measured maxima plus a margin and are GUESS values.
Touching src/space/scenario.cpp maps to ALL runner scenarios in the PR tier.
