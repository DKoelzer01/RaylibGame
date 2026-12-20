---
id: lighting.compute-shader-compile
title: "Compute shader compiles: async, the program cache, cold starts"
kind: subsystem
area: lighting
topics: [shaders, compute, startup, cache]
sources: [src/engine/gpucompute.h:Compute_Prewarm, src/engine/gpucompute.h:ProgramCache_Path, src/engine/gpucompute.cpp:ComputeSource, src/engine/shaderasync.cpp:ShaderAsync_Available, "docs/notes/architecture.md Shader compiles"]
paths: [src/engine/gpucompute.cpp, src/engine/gpucompute.h, src/engine/shaderasync.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
The game needs OpenGL 4.3 (compute shaders). Compute programs live in `resources/compute/*.comp` and load through gpucompute.h (`LoadShaderSource` expands `#include` as for world shaders).

**Program cache.** Linked program binaries are saved under `cache/shaders`, keyed by the expanded source and the driver; a binary the driver refuses (after a driver update) is deleted and the shader compiled again. `RAYLIBGAME_SHADER_CACHE` names another directory; `0`, `off` or `false` turns the cache off. `RAYLIBGAME_COLD_SHADERS=1` neither reads nor writes the cache and also adds a unique comment to each compute source so the driver's own cache misses: use it to measure a cold start. `HotShader` uses the same cache (`ProgramCache_Path`, `_Load`, `_Save`).

**Cold cost.** From the notes: on the user's PC about 2.9 s for `fluid_step.comp` (deleted with the GPU fluid sim, #4907) and 2.5 s for `terrain_density.comp`; about 37 s in total on the runner's first start. The comment in gpucompute.cpp gives ~8 s and ~5 s for the same two (machine not stated).

**Async compiles.** `ShaderAsync_Available()` is true when the driver has `GL_KHR_parallel_shader_compile` or the ARB form. `Compute_Prewarm(paths)` then starts compiles in the background while the loading screen draws; a later `ComputeProgram::load` of the same path takes the finished program. `Compute_PrewarmPending()` counts those not finished.
- `RAYLIBGAME_ASYNC_SHADERS=0`: off.
- On the headless Linux platform (the server and the runner) it is off unless `RAYLIBGAME_ASYNC_SHADERS=1`: the driver there does the work when the status is first read, so it gains nothing.
- Compiler threads = cores / 4, clamped to 1..4 (unlimited threads froze a laptop).

**What a spec writer needs:**
- A change to a `.comp` file changes its cache key: the first run after it pays the compile. A scenario with a short start-up deadline can time out on a loaded runner for this reason.
- Code that uses a compute program keeps its CPU path for the off switches and a failed compile (gpucompute.h says callers do); how callers wait for a prewarm was not read (`ui/shader-progress` covers the loading bar).
- Benches compare like with like: both runs warm, or both with `RAYLIBGAME_COLD_SHADERS=1`.

**Do not:** take the first frame times after editing a shader as a perf regression.
