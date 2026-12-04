---
id: lighting.gotcha-gpu-timer-idle
title: A GPU timer segment also counts GPU idle time
kind: gotcha
area: lighting
topics: [performance, gpu-timer, profiling, sky]
sources: ["docs/notes/incidents.md 2026-11-28", src/engine/scene.cpp:Scene::drawScene, src/engine/gputimer.cpp, "#2143"]
paths: [src/engine/scene.cpp, src/engine/gputimer.cpp]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
**Symptom:** one GPU pass looks expensive in one scene only. In #2143 the `sky` segment of `perf/factory-scale` read about 0.7 ms.

**Cause:** a GPU timer segment runs from one `GpuTimer_Mark` to the next, including time the GPU spends waiting. After the flush that follows the shadow pass (`KickGpu`), a CPU-bound frame leaves the GPU idle inside whatever segment comes next. The sky LUTs were blamed (~0.55 ms) and their sun step coarsened; with the sky turned off the time was still there (incidents.md, 2026-11-28).

**What to do:**
- Turn the suspect off with its env switch and see whether the time goes, before changing it.
- Read the `kick-idle` mark (right after that flush) as waiting, not work.
- `RAYLIBGAME_GPU_FINE=1` (any value but empty or `0`) closes a GPU segment at every CPU mark too, for finer spans.

**Do not:** infer a cause from where a span sits in the frame.
