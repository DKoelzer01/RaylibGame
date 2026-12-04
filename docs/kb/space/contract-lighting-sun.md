---
id: space.contract-lighting-sun
title: The star and rings in rendering: what Space hands to Lighting
kind: contract
area: space
areas: [space, lighting]
topics: [rendering, lighting, star, ring, eclipse]
sources: [src/engine/world.cpp:advanceBodies, src/engine/scene.h:sunEclipse, src/engine/scene.cpp, src/engine/ring.h:RingSystem, src/engine/starmath.cpp:Star_Active, "#1273", "#244"]
paths: [src/engine/scene.cpp, src/engine/scene.h, src/engine/world.cpp, src/engine/ring.cpp, src/engine/starmath.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 e4296734 space-verify
status: draft
---
Rendering, sky and light are Lighting and Graphics'. Space feeds it at three points.

**1. Sun direction.** With `RAYLIBGAME_STAR=1` and a `star` line, `advanceBodies` writes
`world.sunDirection = Star_SunDirection(worldTime)` each step. Space promises a unit vector that turns smoothly,
+X at time 0, one turn per `year`. Without the switch Space writes nothing and Lighting's own day cycle sets it.

**2. Eclipse factor.** `Scene::sunEclipse` (1 = whole disc visible) is computed in scene.cpp from
`Star_VisibilityMany` with the moons as occluders. Lighting multiplies only the direct light's tint by it; ambient
and sky are Lighting's to decide. Space promises a value in 0..1 and exactly 1.0 when the star is off.

**3. Ring drawing.** `RingSystem::drawRocks` and `drawBand` run through the scene's `drawFarExtra` /
`drawPassExtra` hooks. Space promises the instances are placed relative to the render origin; Lighting owns the
passes, the shaders they bind and the far-plane rules.

**Lighting's own switches** nearby, not Space's: `RAYLIBGAME_MOONLIGHT` (default 0.06), `RAYLIBGAME_MOONLIGHT_DIRECT`
(default 0.025), `RAYLIBGAME_MOON_FORCE`, `RAYLIBGAME_MOON_LOG` (scene.cpp).

**Open:** the star's drawn disc size from its radius and distance, and making the star the default sun (#1273, Plan
13 step 1). Turning the switch on by default changes every lighting capture and baseline, so it is a decision for
the user and Lighting, not a Space-only PR (unverified: no ruling found in decisions.md).

Do not: write `world.sunDirection` from anywhere else in space code; tune light colours or intensities in
starmath.cpp (`luminosity` is data on the star line and only stored today: `Star_Luminosity()`).
