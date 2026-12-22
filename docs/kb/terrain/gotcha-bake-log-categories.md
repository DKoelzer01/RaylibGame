---
id: terrain.gotcha-bake-log-categories
title: "Unit tests can count bake log lines per category; the 'Erosion' category is not breach-specific"
kind: gotcha
area: terrain
topics: [erosion, logging, tests]
sources: ["#1682", src/engine/utils/logger.cpp:Log_LinesIn, src/engine/erosion.cpp:routeFinal, src/engine/erosion.cpp:StageHashOn, tests/scenarios/ui_trace_log.cpp]
paths: [src/engine/erosion.cpp, src/engine/utils/logger.cpp, src/engine/utils/logger.h]
confidence: code-verified
supersedes: []
verified: 2026-12-17 d1cae81e lw23-kb-card-1682
status: draft
---
**Symptom.** A unit test asserts on one erosion-bake log line through `Log_LinesIn("Erosion")`; the count does not isolate it.

**Cause.** Every line erosion.cpp's bake logs is `LOG_INFO` under the single category "Erosion": three stage-hash lines gated by RAYLIBGAME_BAKE_STAGE_HASH (`StageHashOn`), the wind dump-face line, and the option-B ponds line, which fires on every B-face bake with kBreach > 0 (default 8 m).

**What to do.** Give a new bake line its own category and assert `Log_LinesIn` grows around the call: `gCategoryLines` increments before the `LogOpen()` check, so it counts every level even with no log.txt open (src/engine/utils/logger.cpp). A LOG_DEBUG line needs `Log_SetLevel(LogLevel::Debug)` first, restoring `Log_Level()` after: the default level is Info in NDEBUG builds, so DEBUG is dropped silently. `kBreach` in `PlanetErosion::routeFinal` is a function-local `static const float` read from RAYLIBGAME_B_BREACH on first call: setenv mid-run cannot change it.
