---
id: lighting.gotcha-headless-uniform-location
title: Headless GL returns location 0 for every uniform
kind: gotcha
area: lighting
topics: [unit-tests, shaders]
sources: [src/platform/rcore_headless.c:NullGL_GetLocation, src/engine/scene.cpp:TreeDepth_Locs]
paths: [src/platform/rcore_headless.c]
confidence: code-verified
supersedes: []
verified: 2026-12-22 83a98d1e kb-review-3893
status: draft
---
**Symptom:** a unit test of a uniform-location cache cannot tell a cached location from a fresh one.

**Cause:** the headless GL answers every `glGetUniformLocation` / `glGetAttribLocation` with 0.

**Do:** let the cache helper take the lookup as a parameter. Production passes `GetShaderLocation`, the test passes a counting stub and asserts the lookup count per program (`TEST(TreeDepthLocs, ResolvedOncePerProgramAndReResolvedOnNewId)` in src/engine/scene.cpp).
