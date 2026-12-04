---
id: lighting.shader-hot-reload
title: HotShader: loading, hot reload and #include for world shaders (a broken edit keeps the old program)
kind: subsystem
area: lighting
topics: [shaders, hot-reload, include, glsl, gotcha]
sources: [src/engine/scene.h:HotShader, src/engine/scene.cpp:HotShader::reloadIfChanged, src/engine/scene.cpp:ExpandShaderIncludes, src/engine/scene.cpp:Scene::applyLightingShader, src/engine/scene.cpp:Scene::drawScene, src/engine/gpucompute.h:ProgramCache_Path]
paths: [src/engine/scene.cpp, src/engine/scene.h, resources/shadow.glsl, resources/hemisphere.glsl]
confidence: code-verified
supersedes: [lighting.gotcha-shader-edit-keeps-old]
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
World shaders are GLSL `#version 330` files in `resources/` loaded through `HotShader` (src/engine/scene.h): `{vsPath, fsPath, shader, vsTime, fsTime, lastCheck, includes}`.

**Reload.** `bool HotShader::reloadIfChanged(bool force = false)` checks the files' modification times at most every 0.5 s per shader and returns true when a new program was swapped in. The times of included files count, so saving `shadow.glsl` reloads every shader that includes it. `Scene::drawScene` calls it each frame for the nine scene shaders: `lighting`, `depth`, `water`, `grass`, `trees`, `treeDepth`, `farSphere`, `parts`, `atmosphereShader`. Other `HotShader`s live in artdraw.cpp (art.vs with art.fs and art_depth.fs), ring.cpp (ring_rocks, ring_band), wardfx.cpp (ward), waterfalls.cpp (waterfall), particles.cpp and instancebatch.cpp (instanced). The star skybox uses plain `LoadShader` (no reload).

**Gotcha: a failed compile is silent on screen.** If the new source fails to compile or link, the previous program stays in use and the log says "Shader <vs> / <fs> failed to compile; keeping previous version". Nothing is drawn differently, so a capture can "prove" a shader change that never ran. Success logs "Shader loaded: <fs path> (id N)". A compile over 50 ms is logged as a warning.
- After a shader edit, read the log for "Shader loaded: <file>" or "failed to compile" before reporting a visual fix.
- An include counts: a typo in `shadow.glsl` fails all eight shaders that include it.
- If unsure the new code runs, change something visible on purpose first.

**#include.** `ExpandShaderIncludes(path, includes, depth)`: a line whose first non-blank text is `#include` with a quoted file is replaced by that file's text, found relative to the including file's folder, nested up to 4 deep. This is the game's own preprocessor, not a GLSL feature. `resources/compute/*.comp` get the same through `LoadShaderSource` (gpucompute.h).

**Program cache.** A linked program is cached on disk, keyed by the raylib version and the expanded vertex and fragment source (plus the driver), so an unchanged shader skips its compile on the next start (`lighting.compute-shader-compile`). A source that fails to compile is never cached: it fails again on every start until fixed.

**Uniform locations.** A reload gives a new program: cached locations are stale. The `lighting` shader's reload calls `Scene::applyLightingShader()`, which fetches its locations again, maps sampler slots and uploads the ore table and the terrain-material table (`matSurface`, `matMul`, `matOver`, `matGlow`, `matCount`). Most other code looks locations up by name each frame, or caches them per `shader.id`.

**Adding a shader:** a `HotShader` member or static, a `reloadIfChanged()` call each frame, per-frame `GetShaderLocation` (or refetch when it returns true). Lit shaders include `shadow.glsl` and `hemisphere.glsl`.

**Do not:** cache a uniform location once at start-up for a `HotShader`; expect a broken edit to show an error on screen.
