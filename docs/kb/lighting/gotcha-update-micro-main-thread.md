---
id: lighting.gotcha-update-micro-main-thread
title: Plot::updateMicro uploads finished micro meshes on the main thread inside draw, with no profiler zone
kind: gotcha
area: lighting
topics: [plots, performance, meshing, profiling]
sources: [src/engine/plots.cpp:Plot::updateMicro, src/engine/plots.cpp:Plot::draw, src/engine/plots.cpp:Plot::drawDepth, "#3405"]
paths: [src/engine/plots.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 e029f3f8 kb-lighting-profiler-cards-3893k
status: draft
---
**Symptom:** an edit frame's cpu:parts or cpu:shadow tail grows with the number of dirty micro sections and no zone name explains it.

**Cause:** Plot::updateMicro (src/engine/plots.cpp, #3405) runs on the main thread at the top of both Plot::draw and Plot::drawDepth. Each call swaps out the worker results and uploads every finished micro section's mesh on the main thread: UnloadMesh of the old mesh, MemAlloc + memcpy of pos/nrm/col/sky, UploadMesh tagged with GpuMemTag "parts micro" - twice per section, the near mesh and the downsampled far mesh; then it starts up to 4 new jobs per frame via WorldJobs().submit (JobTag::ChunkMesh; the worker meshes near and far). It has no PROFILE_SCOPE zone of its own, so its cost hides inside the cpu:parts window (the draw path) and the cpu:shadow window (drawDepth through the shadow pass) and scales with the edit footprint.

**What to do:** read its cost as part of those windows (lighting.cpu-mark-windows); do not look for a "micro" zone - none exists. The uploads pass no indices (lighting.gotcha-plot-mesh-no-indices); the remesh itself happens only inside draw (lighting.gotcha-plot-remesh-only-by-draw).
