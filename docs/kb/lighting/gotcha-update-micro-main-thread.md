---
id: lighting.gotcha-update-micro-main-thread
title: Plot::updateMicro uploads finished micro meshes on the main thread, inside Plot::draw only
kind: gotcha
area: lighting
topics: [plots, performance, meshing, profiling]
sources: [src/engine/plots.cpp:Plot::updateMicro, src/engine/plots.cpp:Plot::draw, "#3405", "#3564"]
paths: [src/engine/plots.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 83a98d1e kb-review-3893
status: draft
---
**Symptom:** an edit frame's cpu:parts tail grows with the number of dirty micro sections.

**Cause:** `Plot::updateMicro` (#3405) runs on the main thread from `Plot::draw`, its only caller; `Plot::drawDepth` neither rebuilds nor uploads (#3564), so a part placed this frame casts its shadow from the next. Each call uploads every finished micro section, near and far mesh (UnloadMesh, MemAlloc + memcpy, UploadMesh, GPU tag "parts micro"), then starts up to 4 jobs on `WorldJobs` (`JobTag::ChunkMesh`).

**What to do:** read the zones `plot micro` (whole call) and `plot micro upload`, both inside the cpu:parts window (lighting.cpu-mark-windows). The uploads pass no indices (lighting.gotcha-plot-mesh-no-indices); the remesh happens only inside draw (lighting.gotcha-plot-remesh-only-by-draw).
