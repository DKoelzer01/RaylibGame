---
id: lighting.sky-light-ambient
title: "Sky light, ambient and moonlight: how dark places get dark"
kind: subsystem
area: lighting
topics: [lighting, caves, night, ambient, moon, switch]
sources: [src/engine/scene.cpp:Scene::drawScene, src/engine/voxel.h:gSkyProbes, src/space/main.cpp, src/engine/voxel.cpp, tests/scenarios/light_pit_sun.cpp, "docs/notes/architecture.md", "#369", "#897", "#898", "#1067", "#1166", "#224"]
paths: [src/engine/scene.cpp, src/engine/voxel.cpp, src/engine/voxel.h, src/space/main.cpp, resources/lighting.fs, resources/hemisphere.glsl]
confidence: code-verified
supersedes: [lighting.switch-sky-probes]
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
Three terms decide how bright an unlit surface is.

**Sky light (per vertex, `fragSky`).** Baked when terrain is meshed (voxel.cpp): depth below the surface times an openness probe of short rays (#369, `gSkyProbes`, only on nodes with stride <= 2), so overhangs darken. Under the surface and less than 40 m down, a vertex that can see the sky gets at least 0.6 x (1 - depth / 40 m) of its open share (#898, stride <= 1): cave mouths and pits stay lit near the opening. A column open straight up to the surface gets at least 0.85 at any depth (#1067: shafts are lit to the bottom). Because it is baked into the mesh, a change to it shows only after a remesh.

**Ambient.** A base ambient of 1/255 that fades to 0 under an atmosphere and stays on airless bodies (#897); under air the sky adds ambient by day. Hemisphere ambient and ground bounce come from `hemisphere.glsl`. Cloud cover and lightning lift the ambient a little.

**Night.** Deep in twilight (sun about 5 degrees under the horizon) with a moon up, the moon takes over the one directional light and its shadow cascades (#224); the sky keeps the real sun. Direct moonlight is 0.025 of the sun at full moon. The moonlit-sky ambient scale is 0.06 (#1166; earlier 0.09, 0.12, 0.25), halved while the moon lights directly. Contact shadows are at most 0.4 strong by day and off by moonlight. Far bodies and rings are always lit by the real sun: the far pass sets `sunDir` and `ctx.sunDir` from `sunDirection`, not from `lightDirection` (the moon at night, #1859). Keep it so when changing the light source.

**Light from lamps** is separate: `lighting.local-lights` and `lighting.light-grid`.

**Switch: `RAYLIBGAME_SKY_PROBES`.** `gSkyProbes` (voxel.h) defaults to `true`. main.cpp reads the variable with plain `getenv`, not `EnvFlag`: when it is set, probes are on only if its first character is `1`. So unset = on, `1` = on; `0`, `off`, `false`, an empty value or any other text = off. Off means sky light from depth alone (and no cave-mouth or shaft terms): overhangs and cave mouths change brightness. Set it before the world loads; the term is baked at meshing.

**Other switches (exact names, plain `getenv`):**
- `RAYLIBGAME_CAVE_MOUTH_SKY=0`: the depth term alone at mouths. `RAYLIBGAME_SHAFT_SKY=0`: no shaft term. `RAYLIBGAME_SKY_UNHINTED=0`: old depth for dug blocks.
- `RAYLIBGAME_AMBIENT_BASE=<float>`: base ambient under air, default 0 (1 = the old look).
- `RAYLIBGAME_MOONLIGHT=<float>`: default 0.06. `RAYLIBGAME_MOONLIGHT_DIRECT=<float>`: default 0.025.
- `RAYLIBGAME_MOON_FORCE=1` (a full moon 45 degrees up whenever it is night; tests), `RAYLIBGAME_MOON_LOG=1`.
- `RAYLIBGAME_HEMI=0`, `RAYLIBGAME_BOUNCE=0`.
- `RAYLIBGAME_SHOW_SKY=<int>`: the `debugSky` view of the sky-light term.

Env switch styles differ across the code (`water.gotcha-env-flag-styles`): read the exact `getenv` line before an A/B.

**Tests:** `light/pit-sun` carves a 6 x 6 x 6 m pit with the sun 80 degrees up and records views from the rim, the floor and the nearest cave mouth; its checks only gate that the views happened: a person judges the look.

**Decision:** sky light seeded into the light grid through cave mouths is deferred (#1765; `lighting.decision-render-rulings`).

**Do not:** judge a darkness change from one camera; record it (the `capture` skill) from inside and outside.
