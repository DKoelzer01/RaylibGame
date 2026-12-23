---
id: terrain.switch-caves
title: Cave switches
kind: switch
area: terrain
topics: [caves, env, switches]
sources: [src/engine/voxel.cpp, src/engine/voxel.cpp:PlanetField::prepareBlock, "#1022", "#2070", "#1076", "#2744", src/engine/cavekinds.h:kSminK, src/engine/cavekinds.cpp:CaveKinds_Glsl, "#2025"]
paths: [src/engine/voxel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Terrain
status: reviewed
---
All read in `src/engine/voxel.cpp`, default on, off with `=0`:

- `RAYLIBGAME_CAVES`: 0 = the old noise caves instead of the graph (#1022).
- `RAYLIBGAME_CAVE_BANDS`: 0 = band 0 only (#2070). `RAYLIBGAME_CAVE_CONNECT`: connectors between bands.
- Features: `RAYLIBGAME_CAVE_CHAMBERS`, `_CAVE_CAVERNS`, `_CAVE_SHEETS`, `_CAVE_SINKHOLES`,
  `_CAVE_FISSURES` (#1076), `RAYLIBGAME_CRYSTAL_CAVES`.
- `RAYLIBGAME_CAVE_WALLS`: 0 = the walls as first merged.
- `RAYLIBGAME_CAVE_MINWALL`: the smooth-min merge of bore cuts (`cavekinds.h:kSminK`), removing thin rock between
  two bores (#2025); 0 = plain min. CPU in `voxel.cpp`; the shader gets the constant from `CaveKinds_Glsl`.
- `RAYLIBGAME_DEEP_GRID`: 0 = blocks under the surface band take the per-sample CPU path (#2744).

Values: `RAYLIBGAME_CAVE_ABUNDANCE` 0 to 2, default 1; `RAYLIBGAME_CAVE_MOUTH_ODDS` default 0.6 (the user's
value, 2026-11-20); `RAYLIBGAME_CAVE_MOUTH_RISE` default 5. Others exist (`CAVE_MOUTH_SEARCH`,
`CAVE_CHAMBER_SOLIDS`, `CAVE_RADIAL_CULL`, `CAVE_HALL_BOX`, `CAVE_HALL_SWELL`): read the code before use.

Unit tests skip themselves when their switch is off (`Voxel.CaveBandNetworksKeepToTheirDepths`,
`Voxel.FaultFissuresFollowTheFaultLines`). An A/B compares volumes and costs, not positions
(`terrain.invariant-cave-rng-order`). None is in the bake key (caves are not baked).
