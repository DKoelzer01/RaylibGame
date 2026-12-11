---
id: lighting.gotcha-default-on-env-switches
title: Default-on render switches read e[0] != '0': only a value starting with 0 turns them off
kind: gotcha
area: lighting
topics: [env, render]
sources: [src/engine/envflag.h:EnvFlagOr, src/engine/scene.cpp, src/engine/wind.cpp, src/engine/scenetarget.cpp, src/engine/skyphys.cpp, "#3042"]
paths: [src/engine/envflag.h, src/engine/scene.cpp, src/engine/scenetarget.cpp]
confidence: doc-derived
supersedes: []
verified: 2026-12-10 e4322e9f kb-review
status: draft
---
Several default-on render switches (WIDE_SHADOWS, WIND, SSAO, AUTO_EXPOSURE, BLOOM, WATER_SSR, SKY_PHYS; list from proposal #27, not re-checked line by line) are read as `e[0] != '0'`. Only a value starting with '0' turns them off: "off", "false" and "" leave them on. `EnvFlag` is for default-off switches; `EnvFlagOr(name, true)` (envflag.h) is the helper for default-on ones. For an A/B, set the variable to exactly 0, and use `EnvFlagOr` in new code. Tracked in #3042.
