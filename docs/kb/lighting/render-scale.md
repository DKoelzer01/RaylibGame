---
id: lighting.render-scale
title: Render scale: scene target at 50-100 % of the window, upscaled
kind: subsystem
area: lighting
topics: [render-scale, scene-target, post, settings]
sources: [src/engine/scenetarget.cpp:SceneTarget_SetRenderScale, src/engine/scenetarget.cpp:SceneTarget_Begin, "#3383", "#3389", "#3399", "docs/notes/decisions.md TAA and render scale"]
paths: [src/engine/scenetarget.cpp, src/engine/scenetarget.h, src/space/menus.cpp, src/space/slideshow.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
The scene target is round(window x scale) per side, clamped 0.25..1 (setting 50/67/75/85/100 %, `renderscale` in settings.txt, default 100, Graphics tab row, live). `SceneTarget_Begin` creates the target at the scaled size and sets the viewport; `SceneTarget_End` composites into `ldrTex` and an upscale pass draws to the window: Catmull-Rom in 5 bilinear taps (`kFsUpscale`), or the FXAA pass when FXAA is on. HUD, hands and screenshots stay native. Hi-Z, bloom, the water SSR source and the local-light tiles follow the target size; ANY viewport reset inside the scene pass breaks the scale. Overrides: `RAYLIBGAME_RENDER_SCALE` (0.5 or 50) beats `--render-scale N` (`SceneTarget_ForceRenderScale`) beats the setting; `RAYLIBGAME_UPSCALE=bilinear` is the A/B filter. At 100 % the path is the old one. If the upscale shader or LDR target fails it falls back to 100 %. API: `SceneTarget_SetRenderScale / RenderScale / RenderSize / OutputSize`.

**Ruling (user 2026-12-09):** default 100 % for everyone, no automatic lowering; TAA is a later fifth AA value (`lighting.taa`). **Not verified at < 100 %:** SSAO and contact shadows, local lights, terrain picking, reflective water at full size; the GPU gain is unmeasured. **Gotcha (#3399):** `Slideshow_Unload` must draw the queued rlgl batch before unloading its textures, or the loading screen's last frame shows the font atlas. Scenario `render/render-scale`.
