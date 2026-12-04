---
id: core.gl-main-thread
title: raylib and OpenGL calls only on the main thread
kind: invariant
area: core
topics: [threads, gl, jobs, uploads]
sources: [src/engine/jobsystem.h:JobSystem, src/engine/worldtypes.h:Chunk, src/engine/terraingpu.h:TerrainGpu_Pump, src/engine/terrainarena.h:TerrainArena_Upload, src/engine/foliage.h:Foliage_Upload, src/engine/glcaps.h:GL_Caps, src/engine/artregistry.h]
paths: [src/engine/jobsystem.h, src/engine/terraingpu.h, src/engine/terrainarena.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
The GL context belongs to the main thread. "Jobs must not touch raylib/GL: workers produce CPU data and the main thread
uploads it" (jobsystem.h).

The pattern everywhere: a worker fills a plain CPU struct (mesh data, instance lists, a loaded file); the main thread
takes finished results once a frame and makes the GL calls. Headers mark the main-thread side in comments:
`TerrainGpu_Pump()` ("main thread, once a frame"),
`GL_Caps()` ("main thread, context current"); art files "load on the job system; results appear on the main thread".

This covers raylib too: `LoadTexture`, `LoadShader`, `UploadMesh`, `rl*`, `Draw*`, and `GetTime()`-style window calls
belong on the main thread.

Also main-thread only: a body's LOD state (`Planetoid::nodes`, `drawList`: "main thread only").

If broken: crashes or silent GL errors that depend on the driver and on timing; often only on one machine.
