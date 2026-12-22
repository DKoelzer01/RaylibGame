---
id: space.star
title: "The star (stage 1): sun direction and eclipses from a body"
kind: subsystem
area: space
topics: [star, sun, eclipse, lighting]
sources: [src/engine/starmath.h, src/engine/starmath.cpp:Star_Configure, src/engine/starmath.cpp:Star_Active, src/engine/starmath.cpp:Star_SunDirection, src/engine/world.cpp:advanceBodies, src/engine/scene.h:sunEclipse, src/engine/scene.cpp, "#1273", "#244"]
paths: [src/engine/starmath.cpp, src/engine/starmath.h, src/engine/world.cpp, src/engine/scene.cpp, resources/data/bodies.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 fact-check
status: reviewed
---
**What it is.** Plan 13 step 1 (#1273). The `star sol` line of bodies.txt is not a `Planetoid`: `generateWorld` hands
it to `Star_Configure(radius, luminosity, distance, year)`, and `ReloadSystemDef` skips it as "not a body in the
scene". The star counts as configured only when distance > 0 and year > 0.

**Off by default.** `Star_Active()` = configured and `EnvFlag("RAYLIBGAME_STAR")` (`space.switch-star`). When off,
`sunDirection` keeps its default ({1,0,0}, scene.h; day and night come from Terra's spin) and no eclipse is computed.

**Stage 1 model.** Terra stays at the origin; the star circles it. `Star_Position(t)` and `Star_SunDirection(t)` give
the star's place and the unit direction to it; the direction is +X at t = 0 and turns once per `year` (`year=345600` s on the
`star sol` line = 96 game days of 3600 s, four 24-day seasons, #3328, ruling 2026-12-09; guard
`TEST(WorldProfile, SolYearIsNinetySixDays)`). `advanceBodies` writes it to `world.sunDirection` each step.

**Eclipses.** `Scene::sunEclipse` (scene.h, default 1.0) is the share of the star's disc left uncovered at the
camera. scene.cpp computes it with `Star_VisibilityMany(eye, starPos, Star_Radius(), occluders, n)` and multiplies the
direct light's tint by it; sky and ambient light keep their own values.

**Pure helpers** (no state, unit-tested): `Star_YearSeconds`, `Star_GMForOrbit`, `Star_PeriodForGM`,
`Star_OrbitPosition`, `Star_OrbitVelocity`, `Star_LightDirection`, `Star_DiscCover`, `Star_Visibility`.

**Guards:** scenarios `space/star-year` (direction at 0, 1/4, 1/2 and 1 year) and `space/star-eclipse` (sunEclipse
above 0.99 in the open, below 0.01 behind Luna at 300 km); unit tests `StarMath.*` (`space.test-map-unit`).

**Open in #1273:** the disc's drawn size from radius and distance, and Terra on a real orbit round the star, which
waits for body frames (#667).

Why a flag: the star changes every lighting baseline; it stays opt-in until Lighting accepts it
(`space.contract-lighting-sun`).

Do not: trust the comment at the top of starmath.h ("Nothing calls these yet", star at the origin): it is out of date
(`space.gotcha-stale-headers`). Do not add the star to `world.objects`: code that walks bodies assumes ground and
gravity.
