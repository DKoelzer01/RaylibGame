---
id: lighting.frame-fog
title: "Frame fog: the per-frame fog in Scene::drawScene and its biome haze keys"
kind: subsystem
area: lighting
topics: [fog, atmosphere, haze, biome-variants]
sources: [src/engine/scene.cpp:Scene::drawScene, src/engine/scene.cpp:ApplyBiomeHaze, src/engine/scene.h, src/engine/biomevariants.h:BiomeVariantDef, src/engine/biomevariants.cpp:BiomeVariants_Parse, src/engine/instancebatch.cpp, src/space/waterfalls.cpp, src/space/avatar.cpp, "#3713", "#3926"]
paths: [src/engine/scene.cpp, src/engine/scene.h, src/engine/biomevariants.h, src/engine/biomevariants.cpp, src/engine/instancebatch.cpp, src/space/waterfalls.cpp, src/space/avatar.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 d304bbd4 kbcards-lighting-4b
status: draft
---
The frame fog is composed once per frame in the `if (atmosphere.enabled)` block of Scene::drawScene (src/engine/scene.cpp) and stored on the scene; nothing else writes fog. Scene::fogColor (linear RGB, default {0,0,0}) and Scene::fogDensity (0 = no fog) in src/engine/scene.h are the scene's global starting values; no per-biome code writes them.

**Per-frame computation (Scene::drawScene).** effFog starts from fogColor, effFogDensity from fogDensity:
- Air: atmDensity = powf(clamp(1 - alt / atmosphere.height, 0, 1), 1.5), alt = the camera's distance to atmosphere.centre minus atmosphere.radius.
- Day: s = dot(atmUp, sun); t = clamp((s + 0.10) / 0.12, 0, 1); day = smoothstep(t). effFog gains skyHorizon times atmDensity (the linear horizon sky, the day sky mixed toward the twilight colour by the glow); effFogDensity gains atmDensity / 35000 (about 35 km to fade a third of the way).
- Weather: cloud cover lerps effFog toward a grey times day by weatherCloud times 0.6; effFogDensity gains atmDensity times (weatherCloud squared over 9000 plus weatherFog over 60). Sources: lighting.weather.
- Biome haze (#3713 slice 1, PR #3926): when the camera's body is a PlanetField and not a moon, the variant id comes from PlanetField::variantAt at the camera's body-local up and its elevation, and ApplyBiomeHaze tints the fog (below).
- Underwater last: alt below 0 and IsUnderwater overrides to fog {0.004, 0.02, 0.035}, density 0.06. Any new tint must be applied before it so underwater wins.

**Where `Scene::Atmosphere` is filled.** One block in src/space/main.cpp ("Atmosphere: the nearest world with a sky") copies the values from that body's `WorldProfile` each frame: a new knob must be copied there or it never reaches the scene. World-file keys (src/engine/worldprofile.cpp): `sky` takes exactly shell, haze and cloud heights (or `none`, as Luna); `aerial` sets `hazeViewScale`, which scales the air share of the fog density (`AerialHazeShare`). A new per-world value needs its own key and `WorldProfile` field.

**ApplyBiomeHaze (src/engine/scene.cpp).** Per-variant keys on BiomeVariantDef (src/engine/biomevariants.h): fogColor[3] and fogDensity, default -1 = not given = no change. fogColor given: tint = lerp(fog, key colour, day), then fog = lerp(fog, tint, atmDensity). fogDensity given: density gains key times atmDensity over 35000 (a multiplier on the base haze share). Parsed from resources/data/biomes.txt (src/engine/biomevariants.cpp): key `fog` takes three linear numbers 0..1, key `fogDensity` one number 0..4, "-" means not given. As of 2026-12-12 no variant in biomes.txt sets either key, so every biome draws the base fog today; the mechanism is in place for sky-art work.

**Output.** effFog and effFogDensity go to the shader uniforms fogColor and fogDensity, and are stored as Scene::frameFog, frameFogDensity and frameFogShell (fogShell: the atmosphere centre plus radius + hazeHeight while the atmosphere is on and effFogDensity is below 0.06, else 0). Readers: src/engine/instancebatch.cpp sets the fogColor, fogDensity and fogShell uniforms from the frame values; src/space/waterfalls.cpp sets fog and fogDensity. The avatar preview pass (src/space/avatar.cpp) saves frameFogDensity, zeroes it under a fixed studio ambient so the preview draws without fog, and restores it after. The 0.06 threshold is also the underwater flag: with the atmosphere on, `effFogDensity >= 0.06f` zeroes the haze LUT factor (`underwaterFog`) and the fogShell height, so changing the underwater override's 0.06 changes what the haze paths count as underwater.

**Tests.** Unit `BiomeFog.DefaultsKeepTheFrameFogAndKeysBlend` (src/engine/scene.cpp): no keys change nothing; full day at sea level makes the fog the key colour and adds the density share; at night the colour stays out but the density still adds; with no air nothing changes.

**Do not:** write per-biome fog into Scene::fogColor or fogDensity - drawScene is the only place fog is composed, and biome tints go through the biomes.txt keys and ApplyBiomeHaze. Related: lighting.physical-sky, lighting.weather, lighting.frame-draw-order.
