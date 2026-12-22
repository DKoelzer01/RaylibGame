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
verified: 2026-12-13 e029f3f8 kb-lighting-profiler-cards-3893k
status: draft
---
CpuMarkOnly (src/engine/gputimer.cpp) charges all CPU time since the previous CPU mark to the zone the current mark names, so `cpu:<mark>` = "the segment since the previous mark" (core.gotcha-gputimer-fluid-segment). Frame marks, in order (src/space/main.cpp, src/engine/scene.cpp:Scene::drawScene): update phase, "pre-draw (uploads, updates)", "clear", "begin-draw", per cascade the CPU marks "shadow:<cascade>:terrain+parts" and "shadow:<cascade>:trees" (no trees in the wide one) and the GPU+CPU marks "shadow:far", "shadow:near", "shadow:wide" (when drawn), then "shadow", KickGpu ending "kick-idle", sky, "far", "mid", "trees", each plot-bearing body's near draw ending "parts", "terrain", "objects", "near", "grass", "water", "translucent", "draw3d", "tonemap".

**cpu:parts** is the "trees" mark to the "parts" mark, not kick-idle to parts. Inside: the near-pass object loop and, per Planetoid::draw (src/engine/world.cpp), SyncGrassBlockers, children->draw, farSphere->ready(), PlotSet::farUpdate, Plot::draw per plot (rebuildDirty, zone `plot remesh`; updateMicro, zone `plot micro`: lighting.gotcha-update-micro-main-thread) and PlotSetFarDraw. Outside: terrain chunks (after the "parts" mark, charged to cpu:terrain), the far and mid passes and the sky work (each has its own mark before "trees"). With several bodies the window between two "parts" marks also holds the first body's terrain chunks.

**Shadow windows.** The shadow pass is split per cascade (#4879, #4881): `cpu:shadow:<cascade>:terrain+parts` holds terrain and `Plot::drawDepth`, `cpu:shadow:<cascade>:trees` the trees, `cpu:shadow:<cascade>` the rest of that cascade (art models), and `cpu:shadow` only what follows the cascades. `Plot::drawDepth` culls and draws but does no rebuild and no upload, so depth-draw costs never land in cpu:parts.

**cpu:pre-draw (uploads, updates)** covers the update phase: placement runs in BuildTool_Update before the mark, so Plot::place/remove costs (markDirty, growBox) land there, not in cpu:parts.

**GPU marks** follow the same rule: `GpuTimer_Mark(name)` charges the segment since the previous mark to `name`, so mark AFTER the pass to measure it. A mark does nothing (GPU and CPU) while the timer is off or outside a frame, so engine code calls it unconditionally. It is on for bench, perf-log and soak runs (src/space/main.cpp) and for profiled scenarios (`GpuTimer_KeepOn`). Idle time counts too: `lighting.gotcha-gpu-timer-idle`.

A bench blaming cpu:parts for an edit frame's tail should check cpu:pre-draw and the cpu:shadow:* marks too (lighting.frame-draw-order, lighting.gotcha-gpu-timer-idle).
