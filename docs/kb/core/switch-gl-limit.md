---
id: core.switch-gl-limit
title: RAYLIBGAME_GL_LIMIT=43: run with every above-4.3 feature off
kind: switch
area: core
areas: [core, lighting]
topics: [gl, env, fallbacks, ab-testing]
sources: [src/engine/glcaps.cpp:GL_Caps, src/engine/glcaps.h:GLCaps, "#286"]
paths: [src/engine/glcaps.cpp, src/engine/glcaps.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
`GL_Caps()` (src/engine/glcaps.cpp) reads `RAYLIBGAME_GL_LIMIT` once, at its first call. Only the exact value `43`
does anything (`strcmp(lim, "43") == 0`): `GLCaps::limited` is true and `clipControl`, `bufferStorage`,
`directStateAccess`, `indirectParameters`, `shaderDrawParameters`, `anisotropic` are all reported false. Any other
value ("4.3", "44", "1") is ignored silently.

Default: unset = the driver's real capabilities.

Use it to exercise the 4.3 fallbacks on a machine that has the newer features (every dev machine here). The log line
tagged `GL` shows "(RAYLIBGAME_GL_LIMIT=43)" when it took effect; check for it, a typo runs the default path.

It does not lower the context version and does not turn compute off: for the no-GPU case see
`core.null-gl-cpu-paths`.
