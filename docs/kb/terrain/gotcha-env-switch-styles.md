---
id: terrain.gotcha-env-switch-styles
title: Terrain env switches come in several styles; a typo runs the default
kind: gotcha
area: terrain
topics: [env, switches, ab-testing]
sources: [src/engine/voxel.cpp, src/engine/world.cpp, src/space/main.cpp, "docs/notes/incidents.md 2026-11-21", src/engine/voxel.cpp:PlanetField::StillWater, src/engine/rivers.cpp:LakeSpillRule]
paths: [src/engine/voxel.cpp, src/engine/world.cpp, src/space/main.cpp, src/engine/rivers.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 59939ba6 kb-cards-water-terrain-3893b
status: reviewed
---
Symptom: an A/B run shows no difference, or a test "passes" with the feature it meant to switch off still on
(incident 2026-11-21: a misspelt switch).

Cause: an unknown env name is silently ignored, and switches are read in different ways:
- default on, off only by a leading `0` (`getenv(X)[0] == '0'`): `RAYLIBGAME_LOD_BRIDGE`,
  `RAYLIBGAME_RIVERS_BAKED`, `RAYLIBGAME_DEEP_GRID`, `RAYLIBGAME_CAVE_FISSURES`, `RAYLIBGAME_EROSION`;
- on only by a leading `1`: `RAYLIBGAME_3D`, `RAYLIBGAME_STREAM_OLD`, `RAYLIBGAME_LOD_JUMP_FADE`; the strata
  switches (`RAYLIBGAME_FOLDS`...) default on but, once set, stay on only with `1`;
- `EnvFlag(X)`: unset, "", "0", "false", "off" are off (`RAYLIBGAME_NO_RIVERS`, `RAYLIBGAME_BAKE_STAGE_HASH`).

So `=false` does not turn off a `'0'` switch, and neither does an EMPTY value: `getenv` returns "" for a variable set
to the empty string, and `s[0] == '\0'` is not `'0'`, so a leading-`0` check treats empty as ON. To switch one off:
`unsetenv` (POSIX), `_putenv(name "=")` (Windows), or `=0`. `EnvFlag("")` IS off.

Read time differs too: `PlanetField::StillWater()` caches `RAYLIBGAME_STILL_WATER` in a function `static` (a test
cannot flip it in-process), while `rivers.cpp:LakeSpillRule` reads per call, so its tests setenv/unsetenv. A new
switch that a test must flip is read per call; one on a hot path is cached.

What to do: code_grep the exact `getenv` name before an A/B; many are read once into a `static`. Confirm in the
run's output that the path changed (a log line, hash or count). Water's twin: `water.gotcha-env-flag-styles`.
