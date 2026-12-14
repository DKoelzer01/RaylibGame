---
id: lighting.cpu-mark-windows
title: What the cpu:parts, cpu:shadow and cpu:pre-draw windows cover
kind: subsystem
area: lighting
topics: [performance, profiler, plots]
sources: [src/engine/gputimer.cpp:CpuMarkOnly, src/engine/scene.cpp:Scene::drawScene, src/engine/world.cpp, src/space/main.cpp]
paths: [src/engine/gputimer.cpp, src/engine/scene.cpp, src/engine/world.cpp, src/space/main.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-14 090fc8da kb-lighting-profiler-cards-3893k
status: draft
---
CpuMarkOnly (src/engine/gputimer.cpp) charges all CPU time since the previous CPU mark to the zone the current mark names, so `cpu:<mark>` = "the segment since the previous mark" (core.gotcha-gputimer-fluid-segment). Frame marks, in order (src/space/main.cpp, src/engine/scene.cpp:Scene::drawScene): update phase, "pre-draw (uploads, updates)", "clear", "begin-draw", the shadow pass ending "shadow", KickGpu ending "kick-idle", sky, "far", "mid", "trees", each plot-bearing body's near draw ending "parts", "terrain", "objects", "near", "grass", "water", "translucent", "draw3d", "tonemap".

**cpu:parts** is the "trees" mark to the "parts" mark, not kick-idle to parts. Inside: the near-pass object loop and, per Planetoid::draw (src/engine/world.cpp), SyncGrassBlockers, children->draw, farSphere->ready(), then Plot::draw per plot - rebuildDirty and updateMicro (no zone of its own: lighting.gotcha-update-micro-main-thread). Outside: terrain chunks (after the "parts" mark, charged to cpu:terrain), the far and mid passes, the sky work and the Main-pass lighting uniforms. With several bodies the window between two "parts" marks also holds the first body's terrain chunks.

**cpu:shadow** covers the shadow pass: each cascade calls obj->drawDepthOnly, reaching Planetoid::drawDepthOnly and Plot::drawDepth per plot (rebuildDirty and updateMicro at the top); depth-draw costs land there, never in cpu:parts.

**cpu:pre-draw (uploads, updates)** covers the update phase: placement runs in BuildTool_Update before the mark, so Plot::place/remove costs (markDirty, growBox) land there, not in cpu:parts.

A bench blaming cpu:parts for an edit frame's tail should check cpu:pre-draw and cpu:shadow too (lighting.frame-draw-order, lighting.gotcha-gpu-timer-idle).
