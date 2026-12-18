---
id: terrain.gotcha-still-water-cache-key
title: "RAYLIBGAME_STILL_WATER changes lake levels but is not mixed into RiverCacheKey"
kind: gotcha
area: terrain
topics: [rivers, switches, lakes]
sources: ["#1688", "#2526", src/engine/voxel.cpp:RiverCacheKey, src/engine/rivers.cpp:LakeSpillRule]
paths: [src/engine/voxel.cpp, src/engine/rivers.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-17 d1cae81e lw23-kb-card-1688
status: draft
---
RiverCacheKey (src/engine/voxel.cpp) mixes the raw strings of eight envs (RAYLIBGAME_RIVER_FALL_CUT, RIVER_PERCHED_OLD, RIVER_STEPS, FALL_POOL, RIVER_CORRIDOR_STORED, RIVER_LEVELS_BAKE, RIVER_PROFILE, LAKE_SPILL - "-" when unset) into the stored river network's cache key, but not RAYLIBGAME_STILL_WATER. LakeSpillRule (src/engine/rivers.cpp) reads both: RAYLIBGAME_LAKE_SPILL=1 turns on the spill-level rule; RAYLIBGAME_STILL_WATER=0 (step 5b's master switch) forces the old rule (level = highest filled height) even with LAKE_SPILL=1. It reads per call, so unit tests setenv at runtime. Consequence: RiverNetwork::Load checks only the stamped key, so a run with RAYLIBGAME_STILL_WATER=0 keeps the same cache key and loads the stored .rivers file silently - wrong lake levels when the network was baked under the spill rule. Workaround until the fix: vary RAYLIBGAME_LAKE_SPILL too (its raw string is in the key) when A/B-testing STILL_WATER. The fix is adding RAYLIBGAME_STILL_WATER to RiverCacheKey's env list.
