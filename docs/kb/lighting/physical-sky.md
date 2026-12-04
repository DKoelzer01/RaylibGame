---
id: lighting.physical-sky
title: Physical sky: Hillaire LUTs, haze and the sky switches
kind: subsystem
area: lighting
topics: [sky, atmosphere, luts, haze]
sources: [src/engine/skyphys.h, src/engine/scene.cpp:Scene::drawScene, resources/skyphys.glsl, resources/skyphys_haze.glsl, "docs/notes/architecture.md Physical sky", "#142", "#819"]
paths: [src/engine/skyphys.cpp, src/engine/skyphys.h, resources/skyphys.glsl, resources/skyphys_haze.glsl, resources/atmosphere.fs]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
The sky and the distance haze come from precomputed scattering tables (src/engine/skyphys.*, #142), on by default.

**Tables (RGBA16F), `SkyPhys_Update` is called each frame under an atmosphere and rebuilds them as the camera height and the sun move:**
- transmittance 256 x 64;
- multiple scattering 32 x 32;
- sky view 192 x 108;
- haze colour 64 x 128 (#819): lit surfaces read haze from this small table instead of remapping the sky view per fragment.

**Shape.** Per the notes the tables are computed over an Earth-sized shell, not the planetoid's own 25 km of air (too short a path to colour the sky); `SkyPhys_LutR` / `SkyPhys_LutRt` / `SkyPhys_LutHeight` give the shell the shaders must use. Sky and haze colour are mixed 35 % toward the older palette (`SkyPhys_Tint`, default 0.35); exposure default 10 (`SkyPhys_Exposure`). The older fog term in `drawScene` adds density 1 / 35 000 per metre under air (about 35 km visibility).

**Where it is used.** `atmosphere.fs` includes `skyphys.glsl` and draws the dome. `lighting.fs`, `trees.fs`, `parts.fs` and `water.fs` include `skyphys_haze.glsl`; `drawScene` binds the haze table on texture unit 15 and sets `skyHaze`, `skyHazeLut`, `skyHazeUp`, `skyHazeSun`, `skyPhysTint` in one loop over exactly those four shaders. Haze is scaled down by cloud cover and is 0 under water. The star skybox is drawn before the dome with a plain `LoadShader` (no hot reload).

**Switches:** `RAYLIBGAME_SKY_PHYS=0` (old analytic sky), `RAYLIBGAME_SKY_PHYS_TINT`, `RAYLIBGAME_SKY_PHYS_EXPOSURE` (read in skyphys.cpp; tint clamped to 0..1), `RAYLIBGAME_SKY_LIMB=0`, `RAYLIBGAME_SKY_CLOUDS_LUT=0` (scene.cpp; off when the value parses as 0); exposure is clamped to >= 0.

**Cost.** The frame's GPU timer marks `sky:luts`, `sky:target`, `sky:stars`, `sky`. A high `sky` number may be waiting, not sky work: `lighting.gotcha-gpu-timer-idle`.

**Do not:** bind another texture on unit 15 in a shader that includes `skyphys_haze.glsl`. A new lit world shader that should fade into haze includes `skyphys_haze.glsl` and must be added to that loop in `Scene::drawScene`, or its `skyHaze` stays 0 and it shows no physical haze.
