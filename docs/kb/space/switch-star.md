---
id: space.switch-star
title: "RAYLIBGAME_STAR: the sun's direction and eclipses from the star body"
kind: switch
area: space
topics: [star, env, lighting]
sources: [src/engine/starmath.cpp:Star_Active, src/engine/world.cpp:advanceBodies, src/engine/scene.h:sunEclipse, tests/scenarios/space_star_eclipse.cpp, resources/data/bodies.txt, "#1273"]
paths: [src/engine/starmath.cpp, src/engine/world.cpp, src/engine/scene.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 1223afdc Space
status: reviewed
---
**Name:** `RAYLIBGAME_STAR`, read by `EnvFlag("RAYLIBGAME_STAR")` in `Star_Active()`. **Default: off** (unset, "",
"0", "false", "off" all mean off).

**On:** if bodies.txt has a valid `star` line, `advanceBodies` sets `world.sunDirection` from the star every step and
scene.cpp dims direct light by `Scene::sunEclipse` when a moon covers the star. **Off:** the old sun direction; 
`sunEclipse` stays 1.0.

**Provisional values (GUESS) on the `star sol` line:** radius 1,000,000 m and distance 200,000,000 m. `year=345600`
(s; 96 game days of 3600 s, four 24-day seasons, #3328, ruling 2026-12-09) and `luminosity=1` are also there. The user confirms them with step 1 of Plan 13 (#1273).

**Tests that set it:** scenarios `space/star-eclipse` and `space/star-year` (both `s.env = RAYLIBGAME_STAR=1`; each
fails its first check "star on" if the switch did not take).

Body frames have their own switch: `water.switch-frames` (`RAYLIBGAME_FRAMES`). The moonlight variables in scene.cpp
(`RAYLIBGAME_MOONLIGHT`, `RAYLIBGAME_MOONLIGHT_DIRECT`, `RAYLIBGAME_MOON_FORCE`, `RAYLIBGAME_MOON_LOG`) are
Lighting's.
