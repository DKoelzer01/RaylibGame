---
id: lighting.taa
title: "TAA (#1924): jitter groundwork B1, resolve B2, the --aa taa mode and its switches"
kind: subsystem
area: lighting
topics: [taa, anti-aliasing, post, switches]
sources: [src/engine/taa.cpp:Taa::ReprojectNdc, src/engine/scenetarget.cpp, resources/post/taa.fs, "#3410", "#3415", "#3430", "#3434", "docs/notes/decisions.md TAA and render scale"]
paths: [src/engine/taa.cpp, src/engine/taa.h, src/engine/scenetarget.cpp, src/engine/scene.cpp, resources/post/taa.fs, resources/post/taa.vs]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
**Status.** TAA is for low-end machines, tied to render scale (`lighting.render-scale`, user ruling 2026-12-09, decisions.md "TAA and render scale"). Not default: MSAA 2x stays. Later steps B3 resets, B4 upscale, B5 dither, B6 reactive mask, B7 menu row (not all merged: check the code). Tuning is by eye only.

**B1 groundwork (#3415)**, switch `RAYLIBGAME_TAA_JITTER=1`, off by default and picture-identical off. `SceneTarget_ApplyProjection` shifts the projection by a Halton(2,3) offset in pixels of the RENDER target (depth untouched); 8 phases at 1:1, scaled by output/render area when upscaling, capped at 32. Anything geometric that reads the projection (frustum, Hi-Z) must call `SceneTarget_PlainProjection()`, not `rlGetMatrixProjection()`. The previous camera is stored body-local in doubles (`Taa::Store / PoseNow / Reprojection`), so reprojection survives render-origin shifts and body spin. A history reset happens on a ground-body change, target re-create, `SceneTarget_ResetHistory()` or `Taa::IsCut` (over 50 m, 60 degrees, or a 0.25 s frame gap; GUESS). Gotcha: raylib's `Matrix` is declared row by row, so a pointer walk is not column-major (`Taa::MatAt` reads by name).

**B2 resolve (#3434)**, `--aa taa` (settings value 4, no menu row until B7) = one MSAA sample, jitter on, and `SceneTarget_End` resolves against a history. Mode off: no history textures, no shader load. Shader `resources/post/taa.vs/.fs` (hot-reloaded): 3x3 Gaussian un-jitter, camera-only reprojection with nearest depth of the 3x3 (reverse-Z, sky by direction), 5-tap Catmull-Rom history, YCoCg variance clip (k 1.25), current weight 0.07 (`Taa::kCurrentWeight`, GUESS), no history when invalid / off screen / behind the camera, NaN guard. `Taa::ReprojectNdc / SampleWeight / BlendWeight` mirror the shader maths for unit tests. Two R11F_G11F_B10F history textures at the output size, lazily created, plus last frame's depth at the render size (#4829: history over 2% nearer than expected is rejected, `Taa::Disoccluded`). The upscale pass draws to the window.

**Reading `reproj` (`Taa::Reprojection`).** With t = the eye step in the previous camera's axes (render metres) and nc the current near plane, the step is in column 2: (m0 t.x / nc, m5 t.y / nc, -t.z / nc) at `MatAt(m,0,2)`, `(1,2)`, `(3,2)`, using the previous m0, m5; all zero when the eye is still. The translation column (m03, m13, m23) is rotation only. With one projection for both frames, trace = 2 + 2 cos(turn).

**Test trap.** The unit-test helper `Yawed` builds poses with nearZ 0.05 m; the game uses 0.5 m, or 0.2 m on a ladder or near terrain or parts (src/space/main.cpp). Set nearZ in a test that pins a threshold on near-plane units.

**Switches.** `RAYLIBGAME_TAA_JITTER=1` jitter without resolve; `=0` inside the mode holds zero offset. `RAYLIBGAME_TAA_CLIP` tunes the clip k. `RAYLIBGAME_TAA_DEBUG=1`: clipped history red, rejected magenta (view only). `RAYLIBGAME_TAA_DEPTH=0` turns the disocclusion test off.

**Pitfalls.** No per-object motion vectors, so movers trail; translucents have no reactive mask. Terrain detail Low forces anti-aliasing off, so TAA is unreachable on Low until B7. **Tests:** unit `Taa.*`; scenarios `render/taa-jitter`, `render/taa-off`, `render/taa-resolve` (needs render).
