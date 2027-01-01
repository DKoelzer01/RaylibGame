---
id: lighting.weather
title: "Weather: a pure function of place and time, drawn as sky state and rain"
kind: subsystem
area: lighting
topics: [weather, rain, lightning, sky, wind]
sources: [src/space/weather.h, src/space/weather.cpp:Weather_At, src/space/weather.cpp:Weather_Update, src/space/weather.cpp:Weather_Draw3D, src/space/main.cpp, src/engine/wind.cpp:Wind_SetFrame, tests/unit/unit_helpers.h]
paths: [src/space/weather.cpp, src/space/weather.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
Weather (src/space/weather.*) exists only on the start planet (the scene's first object) and only when it has air and is not a moon. Nothing is saved: the same seed and world time give the same weather.

**The function.** `Weather_At(world, dir, time)` returns `WeatherState {kind, cloud, precipitation, fog, wind}` for a body-local direction; pure. Three noise fields seeded from the planet's seed: cloud (features about 6 km), humidity (9 km), wind (30 km). The regional wind is 4-12 m/s and the cloud field drifts with it; biome moisture shifts cloud.
- cloud > 0.62: precipitation = (cloud - 0.62) / 0.25. Snow below 1 C; a storm when cloud > 0.78 and warmer than 12 C; else rain.
- cloud 0.45-0.62: overcast.
- Fog: sun near the horizon, humidity > 0.62, wind under 9.5 m/s, ground below 300 m.
- Kinds in order: `WeatherKind {Clear, Cloudy, Rain, Storm, Snow, Fog}` = 0..5.

**Per frame.** `Weather_Update(world, dt, realDt)` (main.cpp, world time and real sim time) eases toward the state at the player (about 20 s) and writes the scene: `world.weatherCloud`, `world.weatherFog`, `world.cloudDrift`, `world.lightning`, `world.lightningDir`. It also feeds the wind field (`Wind_SetFrame`, surface wind = 0.45 x the weather's wind; `lighting.foliage-wind`). Lightning in a storm: a flash every 6-20 s, thunder 0.6-2.4 s later, timed on `GameClock()`; it lights the sky, not a screen overlay (`Weather_DrawHUD` draws nothing). "Reduce flashing" gives one soft glow at 0.35.

**Drawing.** `Weather_Draw3D(world)` is called inside `world.onDraw3D`. It draws nothing below 0.05 precipitation, underground (3 m under the surface), or above the cloud layer. Otherwise up to 1600 x precipitation line primitives (`RL_LINES`) in a box of +-24 m by 16 m around the camera: rain streaks falling at 24 m/s leaning with the wind, or snow crosses at 1.2 m/s. Drops keep no state; columns are fixed to the ground in the body's frame, so walking does not carry the rain along.

**Readers.** `Weather_Here()` (smoothed), `Weather_RainingAt(world, dir)` (crops), `Weather_StormHere()` (animals), `Weather_Name(kind)`.

**Switches and test hooks.**
- `Weather_Force(kind)`: hold a weather at the player (0..5), -1 releases it.
- `RAYLIBGAME_WEATHER_FORCE=<0..5>`: the same from the environment (`atoi`, read once). Scenario use: `s.env = { { "RAYLIBGAME_WEATHER_FORCE", "0" } }` (`visual/small-flora`, `visual/tree-species`: rain streaks hid the subjects).
- `RAYLIBGAME_WEATHER_CLOUD=<0..1>`: cloud cover with no rain.
- `RAYLIBGAME_LIGHTNING_PERIOD=<s>`, `RAYLIBGAME_LIGHTNING_HOLD=1`, `RAYLIBGAME_REDUCE_FLASHING=1`: for captures.

**Tests.** Unit `Weather.*` (weather.cpp), including the ritual tests; no scenario asserts on rain itself (none found by name). `Weather_Update` is unit-testable on `UnitTest::FieldOnlyScene()`: with no start body the forecast target is Clear and the planet branches are skipped (`Wind_SetFrame(nullptr, ...)` returns early), while a forced or ritual weather still applies; `dt` >= 20 s makes the ease finish in one update. `SetWorldTime` sets the clock it reads through `WorldTime()`.

**Trap: weather leaks between unit tests.** `here`, `forced`, the ritual call and the world clock are process globals. `Weather.RitualHoldsRain` and `.RitualYieldsToForce` leave `Weather_Here().kind == Rain` (they release the ritual but never update again). A test that reads `Weather_Here()` must set its own state first; for Clear: `Weather_CallRitual(-1, 0.0f)`, `Weather_Force(-1)`, then one more `Weather_Update`.

**Do not:** save weather or keep state per drop; take a visual capture or a luminance check without forcing the weather (cloud dims the sun and thickens haze); add a full-screen flash for lightning.
