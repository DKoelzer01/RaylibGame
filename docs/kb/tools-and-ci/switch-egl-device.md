---
id: tools-and-ci.switch-egl-device
title: "RAYLIBGAME_EGL_DEVICE / RAYLIBGAME_EGL_SOFTWARE: picking the EGL device on a headless Linux run"
kind: switch
area: tools-and-ci
topics: [headless, env, egl, gpu]
sources: ["src/platform/rcore_headless.c:InitEGLContext", "src/platform/rcore_headless.c:TryDisplay", "tools/pterodactyl/README.md", "#1606"]
paths: [src/platform/rcore_headless.c, tools/pterodactyl/README.md]
confidence: code-verified
supersedes: []
verified: 2026-12-17 d1cae81e lw23-kb-card-1606
status: draft
---
Read in `src/platform/rcore_headless.c` (InitEGLContext) with EnvIs: the value must be exactly `"1"` (strcmp), not merely start with "1". **Default: all unset.**

`RAYLIBGAME_EGL_DEVICE=N` picks the Nth EGL device in EGL_EXT_platform_device enumeration order; the index is not a stable identifier - it shifts with reboots, driver updates and container GPU config. `RAYLIBGAME_EGL_SOFTWARE=1` allows software renderers (llvmpipe, softpipe, SwiftShader, "Software Rasterizer"); without it they are skipped. SOFTWARE alone does not force software GL: the device loop still accepts the first device that yields a context. `RAYLIBGAME_EGL_LIB` names the libEGL to load first; the fallbacks are the system `libEGL.so.1`/`libEGL.so` and a bundled `lib/libEGL.so.1`.

Startup logs say what a run got: `HEADLESS: N EGL device(s)`, `HEADLESS: device N (<DRM file>)` and the GL_RENDERER/GL_VERSION description line - check GL_RENDERER for llvmpipe before trusting a DEVICE index. Also documented in tools/pterodactyl/README.md.
