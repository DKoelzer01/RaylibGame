---
id: core.null-gl-cpu-paths
title: Hosted CI runs scenarios on a null GL: gameplay must work with every GPU path off
kind: invariant
area: core
areas: [core, tools-and-ci]
topics: [gl, ci, headless, fallbacks, scenarios]
sources: [src/engine/gpucompute.cpp:Compute_Available, src/platform/rcore_headless.c, tools/ci/nogl_scenarios.sh, tools/ci/nogl_exclude.txt, .github/CI.md, CMakeLists.txt, "#792", "#1960", "#2123"]
paths: [src/engine/gpucompute.cpp, src/platform/rcore_headless.c, tools/ci/nogl_scenarios.sh, tools/ci/nogl_exclude.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
The Linux build (`RAYLIBGAME_HEADLESS`, on by default on Linux) uses `src/platform/rcore_headless.c`: an off-screen GL
4.3 context from EGL when there is a GPU, else a **null GL** of stub functions. `RAYLIBGAME_NO_GL=1` forces the null GL.
There, `Compute_Available()` returns false (`RaylibHeadless_GLMode() == 2`) and every GPU path (fluid, terrain density,
arena, tree culling) takes its CPU fallback.

Every PR runs the sandbox-world scenarios this way in 8 hosted shards (`tools/ci/nogl_scenarios.sh`), and "CI ok"
needs them (.github/CI.md); only a failure not listed as known fails a shard.

Rule: simulation and gameplay logic must not depend on a GPU result. A feature that truly needs the GPU path lists its
scenario in `tools/ci/nogl_exclude.txt`, or tags it perf, visual, light, fx or local.

If broken: the PR's "Null-GL scenarios" shard fails while the same scenario passes on the GPU runner.
