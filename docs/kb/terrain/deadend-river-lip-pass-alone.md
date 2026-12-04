---
id: terrain.deadend-river-lip-pass-alone
title: Hanging falls: the lip pass alone, and new falls on rapids
kind: deadend
area: terrain
topics: [rivers, waterfalls]
sources: ["#631", "#2873", C:/Users/dewey/RaylibGame-terrain/build/session-handoff.md, src/engine/rivers.h:RiverNetwork]
paths: [src/engine/rivers.cpp, src/engine/voxel.cpp]
confidence: session-claim
supersedes: []
verified: 2026-12-04 b5be3c6c terrain-verify
status: draft
---
Problem (#631): river water floating over the ground and falls hanging in the air. Cause: levels and lips came from
the bake's ground, but `elevation` then cut each river's valley after the bake, so the ground moved under the water.

Tried and ruled out (Terrain session, late November 2026; numbers from its handoff):
- moving the fall lips alone: the planet-wide count of beds over 3 m above the ground barely moved
  (86,625 -> 85,691 on seed 2554);
- letting the lip pass create new falls on rapids: worse.

What worked: levels follow the cut valley (`RiverNetwork::valleyLevel`), a node pass, lips floored by the 3 nearest
lips upstream within 175 m, and a gorge head. A/B: `RAYLIBGAME_RIVER_FALL_CUT=0` is the behaviour before. Seed 42:
0 of 18 falls hanging afterwards.

