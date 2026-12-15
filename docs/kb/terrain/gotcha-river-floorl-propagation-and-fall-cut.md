---
id: terrain.gotcha-river-floorl-propagation-and-fall-cut
title: A downstream lake's level holds the upstream chain; fall-cut clamps at floorL
kind: gotcha
area: terrain
topics: [rivers, lakes, levels]
sources: [src/engine/rivers.cpp, "#3893"]
paths: [src/engine/rivers.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-terrain-cards-3893zzk
status: draft
---

Both `RiverNetwork` constructors build the floor downstream-first: a lake gets `max(its lake's level, the floor of what it drains to)`, anything else the floor of what it drains to. `kMinLevel` (0.3 m, commented "at the sea") applies where nothing lies downstream — a cell or node whose parent is -1, ending at its sea mouth. The floor only falls going downstream, so one lake's level holds the upstream chain that drains to it at or above that level.

Levels: the height-callback constructor computes `L = max(floorLevel, min(lake ? lakeLevel : fineCap - kDrop, minChild))`, `kDrop = 0.8f`. The bake-native constructor computes `L = max(floorL, min(own, minChild))`, `own` the filled surface for a filled cell, else `groundOf(g) + 0.8f * PlanetErosion::IncisionDepth(area) * headRamp(area)`, `groundOf(g)` the bake's flow height plus the regional shift, and `headRamp` clamping `(area / params.riverArea - 1) / 3` to 0..1 (0 at `params.riverArea`, 1 at 4x).

The fall-cut pass (in the bake-native constructor, gated by `params.fineHeight`, `ero.bFace >= 0` and `RAYLIBGAME_RIVER_FALL_CUT` not `0`) lowers nodes standing over ground another river's valley cut away: `g = cutGround` at the node position, `params.fineHeight(d)` minus the valley cuts of nearby pieces (the piece's own link and its stem, pieces in a lake and pieces beyond `kValleyReach = 175` m excluded). When `g` lies more than `kUnder = 1.0f` below the piece's start level `pc.la`, `lv[k] = max(g - 0.3f, floorL[k])`. Lakes and filled basins keep the flood's level. A lowered node then pulls downstream levels toward it, sources first: `lv[p] = max(floorL[p], min(lv[p], lv[k]))`. Mid-reach, the same `pc.la - kUnder` test samples `cutGround` along the link and moves the fall lip (`fallT`) up.
