---
id: lighting.hdr-scene-target
title: "The scene target: reverse-Z, HDR, exposure, tonemap, bloom and their switches"
kind: subsystem
area: lighting
topics: [rendering, hdr, tonemap, depth, post, switch]
sources: [src/engine/scenetarget.h, src/engine/scenetarget.cpp:Init, src/engine/scenetarget.cpp:SceneTarget_Begin, src/engine/scenetarget.cpp:SceneTarget_SetBrightness, src/engine/scene.cpp:Scene::drawScene, "docs/notes/architecture.md HDR", "#131", "#134", "#135", "#137", "#140", "#933", "#1166", "#3712"]
paths: [src/engine/scenetarget.cpp, src/engine/scenetarget.h, src/engine/scene.cpp, src/space/menus.cpp]
confidence: code-verified
supersedes: [lighting.switch-tonemap, lighting.switch-revz]
verified: 2026-12-12 33c3f7b8 kbcard-hdr-tonemap
status: reviewed
---
The 3D scene is drawn into an offscreen framebuffer (src/engine/scenetarget.cpp), then composited to the window.

**Depth (reverse-Z, #135).** `GL_DEPTH32F_STENCIL8`, `glClipControl` to [0,1], an infinite far plane, depth cleared to 0, depth test `GL_GREATER`. One pass covers a few cm to other planets. A shader or state that assumes "smaller depth is nearer" is wrong here.

**Colour (HDR, #131).** RGBA16F. World shaders write display-encoded colour unclamped; the composite decodes it, applies bloom and auto-exposure, tonemaps and encodes again. `RAYLIBGAME_HDR=0` gives an RGBA8 target copied as it is (no tonemap, exposure or bloom).

**Composite (`SceneTarget_End`).** MSAA resolve; bloom (strength 0.04, no threshold, #140); auto-exposure (log-average of a 64 x 36 grid, key 0.35, clamped to 0.35..1, so it never brightens a scene); tonemap; optional FXAA.

**Other passes it owns.** Hi-Z depth pyramid for next frame's occlusion culling (#134), screen-space contact shadows (#137; `drawScene` sets at most 0.4 strength by day, 0 by moonlight), SSAO with a grounding term (0.75, #933), `SceneTarget_ClearCoverage` (alpha only, before the translucent flush), `SceneTarget_ResolveOpaque` (the water's reflection source). The filter is part of that contract: `resolveTex` is linear-filtered from `Create` (#3041) because the bloom down pass and the water SSR sample it with `texture()`, while the composite and the exposure pass `texelFetch` it and `SceneTarget_ReadHdr` reads it back - they are filter-independent. `depthTex` stays point-sampled.

**API.** `SceneTarget_Available`, `_Begin(clear)`, `_ApplyProjection`, `_SetContact`, `_SetHiZView`, `_HiZ`, `_ResolveOpaque`, `_ClearCoverage`, `_End`, `_SetTonemap`, `_SetBrightness` (-1..+1 EV, #1166), `_SetAntiAliasing`, `_Samples`, `_Fxaa`.

**The composite shaders are strings inside scenetarget.cpp** (HDR composite, exposure compute, bloom down/up, FXAA, Hi-Z). They are not under resources/ and do not hot-reload: changing them needs a rebuild.

**Switch: `RAYLIBGAME_REVZ=0`** (first character `0`; read once in `Init`). The whole scene target is off, also when the driver lacks clip control or a shader fails. `SceneTarget_Available()` is false and `drawScene` draws straight to the window in three depth ranges with depth clears: far (beyond 20 000 m), mid, near (split at 2000 m). Everything above is then gone: no HDR, tonemap, exposure, bloom or scene FXAA, no Hi-Z culling, no contact shadows or SSAO, no water SSR, no coverage clear. Use it to A/B depth precision; a change to `drawScene`'s near pass that touches depth state should be checked both ways.

**Switch: `RAYLIBGAME_TONEMAP=knee|neutral|agx|aces|clip`** (case-sensitive; unknown text, including `knee` itself and unset, gives knee). The composite shader's mode numbers (what `SceneTarget_SetTonemap` takes, clamped 0..5; the `tonemap` field in src/engine/scenetarget.cpp): 0 knee (default) - colour unchanged up to the knee (0.8), then an exponential shoulder towards 1; 1 Khronos PBR Neutral - analytic, no LUT, output stays in 0..1; 2 AgX approx - analytic, NOT the full AgX LUT pipeline: log2 encode plus a smoothstep S-curve over the EV range -8..+4 (linear 0.0039..16.0), its result wrapped in a pow of 2.2 (back to linear) so the composite's pow(1/2.2) display gamma re-encodes it; 3 free - skipped, no LUT-free Tony McMapface; 4 ACES - Narkowicz fit with its 0.6 pre-scale, changes the whole image's contrast; 5 clip - hard clamp at 1. `RAYLIBGAME_TONEMAP_KNEE` moves the knee (clamped 0.1..0.99). Settings: `settings.tonemap` stays 0..2 (menu index); the Graphics tab curve list is Clip, Knee (default 1), ACES, and `kCurve[] = {5, 0, 4}` in src/space/menus.cpp maps those indices to shader modes 5, 0, 4 through `SceneTarget_SetTonemap` each frame. Neutral and AgX are reachable only via the env switch.

**Grading LUT switches:** `RAYLIBGAME_GRADE_LUT=path` (read once in `Init`, HDR only) loads a 1024x32 RGBA8 PNG — a 32^3 strip (red along x inside a 32-wide tile, green along y, blue by tile) — onto `GL_TEXTURE3` and applies it in the composite after the tonemap and display gamma, with trilinear interpolation (LINEAR inside a blue slice, mixed across adjacent blue slices). Unset (the default), the lookup is skipped (`gradeOn=0`) and the output is byte-identical. A missing file or one that is not 1024x32 warns once and is ignored. `RAYLIBGAME_GRADE_LUT_IDENTITY=path` writes the identity strip (the same layout) at startup, for use as a starting point for a grading tool.

**Other switches (read once in `Init`):** `RAYLIBGAME_HIZ=0`, `_CONTACT_SHADOWS=0`, `_SSAO=0`, `_SSAO_STRENGTH`, `_SSAO_RADIUS`, `_GROUNDING_STRENGTH` (0..1), `_AUTO_EXPOSURE=0`, `_EXPOSURE_KEY/_MIN/_MAX`, `_BLOOM=0`, `_BLOOM_STRENGTH`, `_MSAA_SAMPLES`. `RAYLIBGAME_EXPOSURE_LOG=1` prints exposure every ~2 s and stalls (it reads a buffer back).

**In tests:** a luminance check depends on exposure; compare frames taken close together under the same light, or fix exposure (`RAYLIBGAME_AUTO_EXPOSURE=0`).

**Do not:** clamp colour in a world shader (bloom and exposure need the range); take perf numbers with `RAYLIBGAME_EXPOSURE_LOG=1`.

An env `RAYLIBGAME_TONEMAP` or `RAYLIBGAME_BRIGHTNESS`, when set, wins over the settings menu (`SceneTarget_SetTonemap` and `_SetBrightness` return early).
