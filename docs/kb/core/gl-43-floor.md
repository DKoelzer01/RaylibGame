---
id: core.gl-43-floor
title: OpenGL 4.3 is the floor; newer features only behind GL_Caps()
kind: invariant
area: core
areas: [core, lighting]
topics: [gl, compute, fallbacks]
sources: [src/engine/glcaps.h:GLCaps, src/engine/glcaps.cpp:GL_Caps, src/engine/gpucompute.cpp:Compute_Available, src/engine/gpucompute.h, CMakeLists.txt, src/space/main.cpp, "docs/notes/decisions.md OpenGL 4.3 is required (user, 2026-11-13)", "#185", "#286", src/space/recorder.cpp, src/engine/gpumem.cpp, src/platform/rcore_headless.c, "#5056"]
paths: [src/engine/glcaps.h, src/engine/glcaps.cpp, src/engine/gpucompute.cpp, CMakeLists.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
raylib is built for an OpenGL 4.3 core context (`OPENGL_VERSION "4.3"`; `GRAPHICS_API_OPENGL_43` on the headless build).
Without 4.3 there is no window: main.cpp shows the error box "RaylibGame: OpenGL 4.3 required". There is no 3.3
renderer (user ruling, #185).

So a spec may use, without a check: compute shaders, SSBOs, multi-draw indirect (all 4.3).

Anything above 4.3 must test `GL_Caps()` (glcaps.h) and keep its 4.3 path: `clipControl` (4.5), `bufferStorage` (4.4),
`directStateAccess` (4.5), `indirectParameters` (4.6), `shaderDrawParameters` (4.6), `anisotropic` (4.6 or the
extension). `RAYLIBGAME_GL_LIMIT=43` reports them all off (`core.switch-gl-limit`).

`Compute_Available()` is normally true, but false on the null GL (`core.null-gl-cpu-paths`) and callers keep CPU
fallbacks.

If broken: a crash or black output on a 4.3-only driver, which no test machine here has unless `GL_LIMIT` is set.

GL calls raylib does not wrap (e.g. pixel-pack buffer readback, `--video` in src/space/recorder.cpp) need no loader change: include `external/glad.h`, as src/engine/gpumem.cpp does. The null GL (src/platform/rcore_headless.c) has real stubs only for the names in its table; every other name gets `NullGL_Zero`, so such a call does nothing and returns 0.
